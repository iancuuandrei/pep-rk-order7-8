"""
Exact no-go for s=7, q=7 in the class
   C(2) (rows>=3), D(1), b2=b3=0, a_i2=0 (i>=4)          (forced by C(2)+D(1) when all weights are >=0)

Active nodes 0,x,y,z,1 (x=c4,y=c5,z=c6) with a quadrature of order 7:
   e1=8/7+5w, e2=2/7+5w, e3=w   (one-parameter family)
Kernel stage 3:  X_i=b_i(1-c_i)a_i3 satisfies sum X_i = sum X_i c_i = 0  =>  X_i = t/omega'(c_i).
With tau=t*c3:   a_i3 c3 = tau*k_i,  k_i=1/(b_i(1-c_i)omega'(c_i)),  tau=x^2/(2k_4).
(K)  eps.a_3=0   is linear in a65  -> a65 in Q(x)[y]/(Q)
(6b) eps.delta=0            : c3 drops out because of (K)
(6a) 2 eps.c^3 = 3 zeta.c^2 : c3 drops out because eps_3=zeta_3=0
So (6a),(6b) are two conditions on the one-parameter node curve.  All arithmetic is exact, in the quadratic
extension Q(x)[y]/(y^2 - S y + P)  with  S=y+z=e1-x, P=yz=e2-x S.  A common zero of 6a and 6b is a common
zero of the two norms; the script computes both norms as polynomials in x and their gcd.
"""
import sympy as sp

R, X = sp.ring("x", sp.QQ)
K = R.to_field() if hasattr(R, "to_field") else sp.QQ.frac_field(sp.Symbol("x"))
x = K(X) if not hasattr(K, "from_ring") else K.from_ring(X) if False else K.field_new(X) if hasattr(K, "field_new") else K(X)
Fr = lambda p, q=1: K(sp.QQ(p, q))
w = (x**3 - Fr(8, 7) * x**2 + Fr(2, 7) * x) / (5 * x**2 - 5 * x + 1)
S = Fr(8, 7) + 5 * w - x
P = Fr(2, 7) + 5 * w - x * S


class E:
    """u + v*y  in  Q(x)[y]/(y^2 - S y + P)"""
    __slots__ = ("u", "v")

    def __init__(self, u, v=None):
        self.u, self.v = u, v if v is not None else K(0)

    @staticmethod
    def c(o):
        return o if isinstance(o, E) else E(K(o) if isinstance(o, int) else o)

    def __add__(self, o):
        o = E.c(o)
        return E(self.u + o.u, self.v + o.v)

    __radd__ = __add__

    def __neg__(self):
        return E(-self.u, -self.v)

    def __sub__(self, o):
        return self + (-E.c(o))

    def __rsub__(self, o):
        return E.c(o) - self

    def __mul__(self, o):
        o = E.c(o)
        vv = self.v * o.v
        return E(self.u * o.u - P * vv, self.u * o.v + self.v * o.u + S * vv)

    __rmul__ = __mul__

    def norm(self):  # product of the two conjugates y -> S - y
        return self.u * self.u + self.u * self.v * S + self.v * self.v * P

    def inv(self):
        n = self.norm()
        return E((self.u + self.v * S) / n, -self.v / n)

    def __truediv__(self, o):
        return self * E.c(o).inv()

    def __rtruediv__(self, o):
        return E.c(o) * self.inv()

    def __pow__(self, n):
        r = E(K(1))
        for _ in range(n):
            r = r * self
        return r


def setup():
    X_, Y, Z = E(x), E(K(0), K(1)), E(S, K(-1))
    nodes = [E(K(0)), X_, Y, Z, E(K(1))]

    def weight(i):
        poly = [E(K(1))]  # coefficients, ascending
        den = E(K(1))
        for j in range(5):
            if j == i:
                continue
            new = [E(K(0))] * (len(poly) + 1)
            for m, cf in enumerate(poly):
                new[m + 1] = new[m + 1] + cf
                new[m] = new[m] - nodes[j] * cf
            poly = new
            den = den * (nodes[i] - nodes[j])
        num = E(K(0))
        for m, cf in enumerate(poly):
            num = num + cf * Fr(1, m + 1)
        return num / den

    b = {4: weight(1), 5: weight(2), 6: weight(3), 7: weight(4), 1: weight(0)}
    cc = {4: X_, 5: Y, 6: Z, 7: E(K(1)), 1: E(K(0))}
    for m in range(7):  # the quadrature really has order 7
        t = sum((b[i] * cc[i] ** m for i in b), E(K(0))) - Fr(1, m + 1)
        assert t.u == 0 and t.v == 0, m
    return b, cc


def main():
    b, c = setup()
    X_, Y, Z = c[4], c[5], c[6]
    om = {4: (X_ - Y) * (X_ - Z), 5: (Y - X_) * (Y - Z), 6: (Z - X_) * (Z - Y)}
    k = {i: 1 / (b[i] * (1 - c[i]) * om[i]) for i in (4, 5, 6)}
    half = Fr(1, 2)
    tau = X_ * X_ * half / k[4]
    r5 = Y * Y * half - tau * k[5]
    r6 = Z * Z * half - tau * k[6]
    a54 = r5 / X_
    B = {i: b[i] * (1 - c[i]) for i in (4, 5, 6)}
    G = {i: b[i] * (1 - c[i] * c[i]) for i in (4, 5, 6)}

    def eps_zeta(a):
        a64 = (r6 - a * Y) / X_
        eps = {6: b[6] * (1 - Z) ** 2 * half, 5: b[5] * (1 - Y) ** 2 * half - B[6] * a,
               4: b[4] * (1 - X_) ** 2 * half - B[5] * a54 - B[6] * a64}
        t = Fr(1, 3)
        ze = {6: b[6] * (1 - Z) ** 2 * (2 + Z) * t, 5: b[5] * (1 - Y) ** 2 * (2 + Y) * t - G[6] * a,
              4: b[4] * (1 - X_) ** 2 * (2 + X_) * t - G[5] * a54 - G[6] * a64}
        return eps, ze, a64

    Kf = lambda a: sum((eps_zeta(a)[0][i] * k[i] for i in (4, 5, 6)), E(K(0)))
    k0, k1 = Kf(E(K(0))), Kf(E(K(1)))
    lin = k1 - k0
    print("coefficient of a65 in (K): norm numerator degree", lin.norm().numer.degree())
    a = -k0 / lin
    eps, ze, a64 = eps_zeta(a)
    assert (lambda t: t.u == 0 and t.v == 0)(sum((eps[i] * k[i] for i in (4, 5, 6)), E(K(0))))
    ec3 = sum((eps[i] * c[i] ** 3 for i in (4, 5, 6)), E(K(0)))
    E6a = 2 * ec3 - 3 * sum((ze[i] * c[i] ** 2 for i in (4, 5, 6)), E(K(0)))
    d5, d6 = a54 * X_ ** 2, a64 * X_ ** 2 + a * Y ** 2
    E6b = eps[5] * d5 + eps[6] * d6 - ec3 * Fr(1, 3)
    out = {}
    for name, e in (("lin", lin), ("6a", E6a), ("6b", E6b)):
        n = e.norm()
        num, den = n.numer, n.denom
        out[name] = num
        print(f"norm({name}): numerator degree {num.degree()}, denominator degree {den.degree()}")
        print("    numerator factors  :", [(str(f.as_expr()) if f.degree() < 9 else f"<degree {f.degree()}>", m) for f, m in num.factor_list()[1]])
        print("    denominator factors:", [(str(f.as_expr()) if f.degree() < 9 else f"<degree {f.degree()}>", m) for f, m in den.factor_list()[1]])
    g = out["6a"].gcd(out["6b"])
    print("gcd(norm 6a, norm 6b) =", [(str(f.as_expr()), m) for f, m in g.factor_list()[1]] or "constant")
    return out, (b, c, k, tau, eps, ze, a, a54, a64)


def special_case():
    """norm(lin)=0 only for 7x^2-7x+1=0 (x a Lobatto-5 node, w=1/14, {y,z}={1/2,1-x}).  Exact arithmetic in Q(sqrt21)."""
    r = sp.sqrt(21)
    sf = lambda e: sp.nsimplify(sp.radsimp(sp.simplify(e)))
    s = sp.symbols("s")
    for sign in (1, -1):
        x0 = sp.Rational(1, 2) + sign * r / 14
        for y0, z0, lab in ((sp.Rational(1, 2), 1 - x0, "y=1/2"), (1 - x0, sp.Rational(1, 2), "z=1/2")):
            c = {1: sp.Integer(0), 4: x0, 5: y0, 6: z0, 7: sp.Integer(1)}
            b = {}
            for i in c:
                p = sp.Integer(1)
                for j in c:
                    if j != i:
                        p = p * (s - c[j]) / (c[i] - c[j])
                b[i] = sf(sp.integrate(sp.expand(p), (s, 0, 1)))
            om = {4: (x0 - y0) * (x0 - z0), 5: (y0 - x0) * (y0 - z0), 6: (z0 - x0) * (z0 - y0)}
            k = {i: sf(1 / (b[i] * (1 - c[i]) * om[i])) for i in (4, 5, 6)}
            tau = sf(x0**2 / (2 * k[4]))
            r5, r6 = sf(y0**2 / 2 - tau * k[5]), sf(z0**2 / 2 - tau * k[6])
            B = {i: b[i] * (1 - c[i]) for i in (4, 5, 6)}
            lin = sf(B[6] * (y0 / x0 * k[4] - k[5]))
            e6 = b[6] * (1 - z0) ** 2 / 2
            e5 = b[5] * (1 - y0) ** 2 / 2
            e4 = b[4] * (1 - x0) ** 2 / 2 - B[5] * r5 / x0 - B[6] * r6 / x0
            k0 = sf(e4 * k[4] + e5 * k[5] + e6 * k[6])
            print(f"  x=1/2{'+' if sign>0 else '-'}sqrt21/14, {lab}: coefficient of a65 = {lin},  constant term = {k0}",
                  "-> (K) unsolvable" if lin == 0 and k0 != 0 else "-> regular point (covered by the norms)" if lin != 0 else "-> CHECK")


if __name__ == "__main__":
    main()
    special_case()
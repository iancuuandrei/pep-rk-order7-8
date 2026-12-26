"""
Build benchmarks/baselines.json: gold-standard classical explicit RK methods of
order 7 and 8, transcribed from published sources and verified digit-by-digit.

Sources (stored verbatim in ./sources):
  - ode_tableaus.jl            SciML/DiffEqDevTools.jl  (MIT)
  - verner_tableaus.jl         SciML/OrdinaryDiffEq.jl  (MIT)
  - dop853_hairer_scipy1.11.f  E. Hairer & G. Wanner DOP853 Fortran, as bundled in SciPy 1.11
  - BUTCHER97_RATIONAL below   J.C. Butcher, "Numerical Methods for ODEs"

The Julia files are treated as DATA: a tiny recursive-descent parser evaluates
literal arithmetic only (no eval / exec), exactly over the field Q(sqrt(21)).

Verification for every method (nothing is written unless it passes):
  (a) EXACT zero residual over Q or Q(sqrt21) for all classical trees up to p
      (own evaluator over the referee's tree table), when the tableau is exact;
  (b) referee/oracle.py evaluate_bseries_mpmath at 80 digits.
"""

from __future__ import annotations

import json
import re
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from referee.oracle import (  # noqa: E402
    TABLES,
    detect_orders,
    evaluate_bseries_mpmath,
    verify_lock,
)

SRC = HERE / "sources"
OUT = ROOT / "benchmarks" / "baselines.json"
DPS = 80
DIGITS = 100  # digits written for irrational coefficients


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(sqrt(21))
# ---------------------------------------------------------------------------
class Q21:
    """a + b*sqrt(21) with rational a, b."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    @staticmethod
    def lift(x) -> "Q21":
        return x if isinstance(x, Q21) else Q21(x)

    def __add__(self, o):
        o = Q21.lift(o)
        return Q21(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Q21(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-Q21.lift(o))

    def __rsub__(self, o):
        return Q21.lift(o) - self

    def __mul__(self, o):
        o = Q21.lift(o)
        return Q21(self.a * o.a + 21 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def inv(self):
        n = self.a * self.a - 21 * self.b * self.b
        return Q21(self.a / n, -self.b / n)

    def __truediv__(self, o):
        return self * Q21.lift(o).inv()

    def __pow__(self, n: int):
        r = Q21(1)
        for _ in range(n):
            r = r * self
        return r

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def is_rational(self) -> bool:
        return self.b == 0

    def to_mpf(self) -> mp.mpf:
        return (
            mp.mpf(self.a.numerator) / self.a.denominator
            + mp.sqrt(21) * mp.mpf(self.b.numerator) / self.b.denominator
        )

    def exact_str(self) -> str:
        if self.b == 0:
            return str(self.a)
        return f"({self.a})+({self.b})*sqrt(21)"


SQRT21 = Q21(0, 1)


# ---------------------------------------------------------------------------
# Literal-arithmetic parser for Julia right-hand sides
# ---------------------------------------------------------------------------
_TOK = re.compile(
    r"\s*(?:(?P<num>\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)|(?P<id>[A-Za-z_]\w*)|"
    r"(?P<op>//|[-+*/^(),;\[\]])|(?P<str>\"[^\"]*\"))"
)


def tokenize(text: str) -> List[Tuple[str, str]]:
    toks, i = [], 0
    text = re.sub(r"#[^\n]*", "", text)
    while i < len(text):
        m = _TOK.match(text, i)
        if not m:
            if text[i:].strip() == "":
                break
            raise ValueError(f"cannot tokenize near: {text[i:i+40]!r}")
        kind = m.lastgroup
        toks.append((kind, m.group(kind)))
        i = m.end()
    return toks


class Parser:
    """expr := term (('+'|'-') term)*; term := unary (('*'|'/'|'//') unary)*;
    juxtaposition ('2t', '6 (..)') is NOT supported except number*identifier."""

    def __init__(self, toks, names: Optional[Dict[str, Q21]] = None):
        self.t = toks
        self.i = 0
        self.names = names or {}

    def peek(self):
        return self.t[self.i] if self.i < len(self.t) else (None, None)

    def next(self):
        tok = self.peek()
        self.i += 1
        return tok

    def expect(self, val):
        tok = self.next()
        if tok[1] != val:
            raise ValueError(f"expected {val!r}, got {tok}")

    def expr(self) -> Q21:
        v = self.term()
        while self.peek()[1] in ("+", "-"):
            op = self.next()[1]
            r = self.term()
            v = v + r if op == "+" else v - r
        return v

    def term(self) -> Q21:
        v = self.unary()
        while self.peek()[1] in ("*", "/", "//"):
            op = self.next()[1]
            r = self.unary()
            v = v * r if op == "*" else v / r
        return v

    def unary(self) -> Q21:
        if self.peek()[1] == "-":
            self.next()
            return -self.unary()
        if self.peek()[1] == "+":
            self.next()
            return self.unary()
        return self.power()

    def power(self) -> Q21:
        base = self.atom()
        if self.peek()[1] == "^":
            self.next()
            ex = self.atom()
            if ex.is_rational() and ex.a == Fraction(1, 2):
                if base.is_rational() and base.a == 21:
                    return SQRT21
                raise ValueError("only sqrt(21) supported")
            if ex.is_rational() and ex.a.denominator == 1 and ex.a >= 0:
                return base ** int(ex.a)
            raise ValueError("unsupported exponent")
        return base

    def atom(self) -> Q21:
        kind, val = self.next()
        if kind == "num":
            v = Q21(Fraction(val))
            # implicit multiplication like 2c2 or 6t
            if self.peek()[0] == "id" and self.peek()[1] in self.names:
                v = v * self.names[self.next()[1]]
            return v
        if val == "(":
            v = self.expr()
            self.expect(")")
            return v
        if kind == "id":
            if val == "BigInt":
                self.expect("(")
                if self.peek()[0] == "str":
                    v = Q21(Fraction(self.next()[1].strip('"')))
                else:
                    v = self.expr()
                self.expect(")")
                return v
            if val in self.names:
                return self.names[val]
        raise ValueError(f"unexpected token {kind}:{val}")


def parse_scalar(text: str, names=None) -> Q21:
    p = Parser(tokenize(text), names)
    v = p.expr()
    if p.i != len(p.t):
        raise ValueError(f"trailing tokens in {text!r}: {p.t[p.i:]}")
    return v


# ---------------------------------------------------------------------------
# Extract tableaus from the two styles used in ode_tableaus.jl
# ---------------------------------------------------------------------------

def function_body(src: str, name: str) -> str:
    m = re.search(rf"^function {re.escape(name)}\(.*?$", src, re.M)
    if not m:
        raise KeyError(name)
    start = m.end()
    end = re.search(r"^end\s*$", src[start:], re.M).start()
    return src[start : start + end]


def split_statements(body: str) -> List[str]:
    """Join physical lines into statements by bracket depth / trailing operator."""
    out, cur, depth = [], "", 0
    for line in body.splitlines():
        line = line.split("#")[0].rstrip()
        if not line.strip():
            continue
        cur = (cur + "\n" + line) if cur else line
        depth += sum(line.count(c) for c in "([") - sum(line.count(c) for c in ")]")
        if depth == 0 and not re.search(r"(//|[-+*/=,])\s*$", line):
            out.append(cur)
            cur = ""
    if cur:
        out.append(cur)
    return out


def split_matrix(text: str) -> List[List[Q21]]:
    """Parse a Julia matrix literal: rows by newline/';', entries by whitespace.

    Entries look like `-81 // 16` or `-BigInt(..) // BigInt(..)`; whitespace binds
    around `//` and, inside a row, a leading '-' glued to a number starts an entry."""
    inner = text.strip()
    assert inner[0] == "[" and inner[-1] == "]"
    inner = inner[1:-1]
    rows = []
    for raw in re.split(r"[\n;]", inner):
        raw = raw.strip()
        if not raw:
            continue
        raw = re.sub(r"\s*//\s*", "//", raw)
        rows.append([parse_scalar(tok) for tok in raw.split()])
    return rows


def split_vector(text: str) -> List[Q21]:
    inner = text.strip()
    assert inner[0] == "[" and inner[-1] == "]"
    inner = inner[1:-1]
    # join continuation lines ending in an operator, otherwise newline separates
    inner = re.sub(r"//\s*\n", "// ", inner)
    parts = [p for p in re.split(r"[;\n]", inner) if p.strip()]
    return [parse_scalar(p) for p in parts]


def extract_tableau(src: str, name: str):
    stm = split_statements(function_body(src, name))
    A: Dict[Tuple[int, int], Q21] = {}
    b: Dict[int, Q21] = {}
    c: Dict[int, Q21] = {}
    Amat = bvec = cvec = None
    for s in stm:
        m = re.match(r"^\s*A\[(\d+),\s*(\d+)\]\s*=\s*(.*)$", s, re.S)
        if m:
            A[(int(m[1]), int(m[2]))] = parse_scalar(m[3])
            continue
        m = re.match(r"^\s*α\[(\d+)\]\s*=\s*(.*)$", s, re.S)
        if m:
            b[int(m[1])] = parse_scalar(m[2])
            continue
        m = re.match(r"^\s*c\[(\d+)\]\s*=\s*(.*)$", s, re.S)
        if m:
            c[int(m[1])] = parse_scalar(m[2])
            continue
        m = re.match(r"^\s*(A|α|c)\s*=\s*(\[.*\])\s*$", s, re.S)
        if m:
            if m[1] == "A":
                Amat = split_matrix(m[2])
            elif m[1] == "α":
                bvec = split_vector(m[2])
            else:
                cvec = split_vector(m[2])
    if Amat is not None:
        s = len(Amat)
        assert all(len(r) == s for r in Amat), f"{name}: ragged A"
        AA = Amat
        bb, cc = bvec, cvec
    else:
        s = max(max(i for i, _ in A), max(b))
        AA = [[A.get((i + 1, j + 1), Q21(0)) for j in range(s)] for i in range(s)]
        bb = [b.get(i + 1, Q21(0)) for i in range(s)]
        cc = [c.get(i + 1, Q21(0)) for i in range(s)]
    assert len(bb) == s and len(cc) == s
    # row-sum consistency with the independently published nodes c
    for i in range(s):
        assert (sum(AA[i], Q21(0)) - cc[i]).is_zero(), f"{name}: row {i+1} sum != c"
        assert all(AA[i][j].is_zero() for j in range(i, s)), f"{name}: not explicit"
    return AA, bb, cc


# ---------------------------------------------------------------------------
# Hand-transcribed tableaus
# ---------------------------------------------------------------------------
BUTCHER97_RATIONAL = (
    [
        [],
        ["1/6"],
        ["0", "1/3"],
        ["1/8", "0", "3/8"],
        ["148/1331", "0", "150/1331", "-56/1331"],
        ["-404/243", "0", "-170/27", "4024/1701", "10648/1701"],
        ["2466/2401", "0", "1242/343", "-19176/16807", "-51909/16807", "1053/2401"],
        ["5/154", "0", "0", "96/539", "-1815/20384", "-405/2464", "49/1144"],
        ["-113/32", "0", "-195/22", "32/7", "29403/3584", "-729/512", "1029/1408", "21/16"],
    ],
    ["0", "0", "0", "32/105", "1771561/6289920", "243/2560", "16807/74880", "77/1440", "11/270"],
)


def butcher97_sqrt21():
    """constructButcher7 from ode_tableaus.jl (uses t = sqrt(21), slices)."""
    t = SQRT21
    Q = Q21
    F = Fraction
    c2 = (7 + t) / 42
    z = Q(0)
    rows = [
        [],
        [c2],
        [z, 2 * c2],
        [(7 + t) / 56, z, (21 + 3 * t) / 56],
        [(8 - t) / 16, z, (-21 + 6 * t) / 16, (21 - 5 * t) / 16],
        [(-1687 + 374 * t) / 196, z, (969 - 210 * t) / 28, (-381 + 83 * t) / 14, (84 - 20 * t) / 49],
        [(583 - 131 * t) / 128, z, (-2373 + 501 * t) / 128, (4221 - 914 * t) / 288,
         (-9 + 4 * t) / 18, (189 + 35 * t) / 576],
        [(-623 + 169 * t) / 392, z, (435 - 81 * t) / 56, (-1437 + 307 * t) / 252,
         (-2028 - 1468 * t) / 7497, (-21 - 4 * t) / 126, (384 + 80 * t) / 833],
        [(579 - 131 * t) / 24, z, (-791 + 167 * t) / 8, (8099 - 1765 * t) / 108,
         (-1976 + 784 * t) / 459, (70 + 7 * t) / 54, (160 - 80 * t) / 153, (49 - 7 * t) / 18],
    ]
    b = [Q(F(1, 20)), z, z, z, z, Q(F(49, 180)), Q(F(16, 45)), Q(F(49, 180)), Q(F(1, 20))]
    s = 9
    A = [[Q.lift(rows[i][j]) if j < len(rows[i]) else z for j in range(s)] for i in range(s)]
    c = [Q(0), c2, 2 * c2, 3 * c2, Q(F(1, 2)), (7 - t) / 14, Q(F(1, 2)), 3 * c2, Q(1)]
    for i in range(s):
        assert (sum(A[i], Q(0)) - c[i]).is_zero(), f"Butcher7: row {i+1} sum != c"
    return A, b, c


# ---------------------------------------------------------------------------
# Exact order verification in Q(sqrt21)
# ---------------------------------------------------------------------------

def exact_classical_order(A: List[List[Q21]], b: List[Q21], max_order: int = 8) -> int:
    """Largest p <= max_order with u(tau) == 1/gamma(tau) EXACTLY for |tau| <= p."""
    s = len(b)
    trees = TABLES["trees"]
    phis, aphis = [], []
    ok = {r: True for r in range(1, max_order + 1)}
    for rec in trees:
        if rec["order"] > max_order:
            break
        phi = [Q21(1)] * s
        for ci, pw in rec["child_mults"]:
            for i in range(s):
                phi[i] = phi[i] * (aphis[ci][i] ** pw)
        aphi = [Q21(0)] * s
        for i in range(1, s):
            acc = Q21(0)
            for j in range(i):
                if not A[i][j].is_zero() and not phi[j].is_zero():
                    acc = acc + A[i][j] * phi[j]
            aphi[i] = acc
        phis.append(phi)
        aphis.append(aphi)
        u = Q21(0)
        for i in range(s):
            if not b[i].is_zero():
                u = u + b[i] * phi[i]
        if not (u - Q21(Fraction(1, rec["gamma"]))).is_zero():
            ok[rec["order"]] = False
    p = 0
    for r in range(1, max_order + 1):
        if not ok[r]:
            break
        p = r
    return p


# ---------------------------------------------------------------------------
# DOP853: 30-digit published decimals, plus a 60-digit refinement
# ---------------------------------------------------------------------------

def parse_dop853():
    txt = (SRC / "dop853_hairer_scipy1.11.f").read_text(encoding="latin-1")
    # join Fortran continuation lines, uppercase, keep PARAMETER lists
    lines = []
    for ln in txt.splitlines():
        if ln[:1] in "Cc*!":
            continue
        if len(ln) > 5 and ln[5] not in (" ", "0") and ln[:5].strip() == "":
            lines[-1] += ln[6:]
        else:
            lines.append(ln)
    vals: Dict[str, str] = {}
    for ln in lines:
        for m in re.finditer(
            r"\b([ABC]\d{1,4})\s*=\s*([-+]?\s*\d*\.?\d*(?:[DE][-+]?\d+)?)", ln.upper()
        ):
            v = m[2].replace(" ", "").replace("D", "E")
            if v and m[1] not in vals:
                vals[m[1]] = v
    s = 12
    A = [["0"] * s for _ in range(s)]
    b = ["0"] * s
    for k, v in vals.items():
        if k[0] == "B" and k[1:].isdigit() and 1 <= int(k[1:]) <= 12:
            b[int(k[1:]) - 1] = v
        if k[0] == "A":
            d = k[1:]
            if len(d) == 2:
                i, j = int(d[0]), int(d[1])
            elif len(d) == 3:
                i, j = int(d[:2]), int(d[2])
            else:
                i, j = int(d[:2]), int(d[2:])
            if i <= 12 and j < i:
                A[i - 1][j - 1] = v
    return A, b, vals


def refine_on_support(A, b, p: int, dps: int = 110, iters: int = 4):
    """Newton (minimum-norm) refinement of the NONZERO coefficients only, so the
    published sparsity pattern is preserved. Returns strings with 90 digits."""
    from arena.polisher import eval_residual_and_jacobian_mp

    s = len(b)
    with mp.workdps(dps):
        x, support, k = [], [], 0
        for i in range(1, s):
            for j in range(i):
                x.append(mp.mpf(A[i][j]))
                if x[-1] != 0:
                    support.append(k)
                k += 1
        for i in range(s):
            x.append(mp.mpf(b[i]))
            if x[-1] != 0:
                support.append(k)
            k += 1
        hist = []
        for it in range(iters):
            r, J = eval_residual_and_jacobian_mp(x, s, p, p, dps=dps)
            res = max(abs(v) for v in r)
            hist.append(mp.nstr(res, 4))
            if res < mp.mpf(10) ** (-85):
                break
            n = len(support)
            N = mp.matrix(n, n)
            g = mp.matrix(n, 1)
            Js = [[row[k] for k in support] for row in J]
            for a in range(n):
                g[a] = -mp.fsum(Js[m][a] * r[m] for m in range(len(r)))
                for c in range(a, n):
                    val = mp.fsum(Js[m][a] * Js[m][c] for m in range(len(r)))
                    if a == c:
                        val += mp.mpf(10) ** (-60)
                    N[a, c] = val
                    N[c, a] = val
            dx = mp.lu_solve(N, g)
            for a, kk in enumerate(support):
                x[kk] += dx[a]
        AA = [["0"] * s for _ in range(s)]
        k = 0
        for i in range(1, s):
            for j in range(i):
                AA[i][j] = mp.nstr(x[k], 90) if x[k] != 0 else "0"
                k += 1
        bb = [mp.nstr(x[k + i], 90) if x[k + i] != 0 else "0" for i in range(s)]
    return AA, bb, hist


# ---------------------------------------------------------------------------
# Catalogue
# ---------------------------------------------------------------------------
CATALOGUE = [
    # key, function in ode_tableaus.jl, s, p, citation
    ("RK97_Verner_SharpClassic", None, 0, 0, ""),
]

JULIA_METHODS = [
    ("Vern7", "constructVerner7", 10, 7,
     "J.H. Verner, 'most efficient' RK7(6) 10-stage (Vern7 of OrdinaryDiffEq.jl)"),
    ("VernerEfficient7_2010", "constructVernerEfficient7", 10, 7,
     "J.H. Verner, Numerically optimal RK pairs with interpolants, Numer. Algorithms 53 (2010)"),
    ("VernerRobust7", "constructVernerRobust7", 10, 7,
     "J.H. Verner, 'most robust' RK7(6) 10-stage"),
    ("EnrightVerner7", "constructEnrightVerner7", 10, 7,
     "W.H. Enright, J.H. Verner, efficient RK7(6), SIAM J. Numer. Anal. 30 (1993)"),
    ("ClassicVerner7", "constructClassicVerner7", 10, 7,
     "J.H. Verner, Explicit RK methods with estimates of the LTE, SIAM J. Numer. Anal. 15 (1978)"),
    ("TanakaYamashitaEfficient7", "constructTanakaYamashitaEfficient7", 10, 7,
     "M. Tanaka, S. Muramatsu, S. Yamashita, On the optimization of some nine-stage 7th-order RK (1992)"),
    ("TanakaYamashitaStable7", "constructTanakaYamashitaStable7", 10, 7,
     "M. Tanaka, S. Muramatsu, S. Yamashita (1992), stability-optimised"),
    ("SharpSmart7", "constructSharpSmart7", 11, 7,
     "P.W. Sharp, E. Smart, Explicit RK pairs with one more derivative evaluation (1993)"),
    ("CooperVerner8a", "constructCooperVerner8", 11, 8,
     "G.J. Cooper, J.H. Verner, Some explicit RK methods of high order, SIAM J. Numer. Anal. 9 (1972)"),
    ("CooperVerner8b", "constructCooperVerner82", 11, 8,
     "G.J. Cooper, J.H. Verner (1972), conjugate sqrt(21) -> -sqrt(21) member"),
    ("Curtis8", "constructCurtis8", 11, 8,
     "A.R. Curtis, An eighth order RK process with eleven function evaluations, Numer. Math. 16 (1970)"),
    ("Vern8", "constructVerner8", 13, 8,
     "J.H. Verner, 'most efficient' RK8(7) 13-stage (Vern8 of OrdinaryDiffEq.jl)"),
    ("EnrightVerner8", "constructEnrightVerner8", 13, 8,
     "W.H. Enright, SIAM J. Numer. Anal. 30 (1993)"),
    ("ClassicVerner8", "constructClassicVerner8", 13, 8,
     "J.H. Verner, SIAM J. Numer. Anal. 15 (1978)"),
    ("DVERK78", "constructdverk78", 13, 8, "J.H. Verner, DVERK78"),
    ("TsitourasPapakostas8", "constructTsitourasPapakostas8", 13, 8,
     "Ch. Tsitouras, S.N. Papakostas, Cheap error estimation for RK methods, SISC 20 (1999)"),
    ("RKF78", "constructRKF8", 13, 8, "E. Fehlberg, NASA TR R-287 (1968), RK7(8)13"),
    ("DormandPrince8", "constructDormandPrince8", 13, 8,
     "P.J. Prince, J.R. Dormand, RK8(7)13M, J. Comput. Appl. Math. 7 (1981)"),
]


def q21_to_str(x: Q21) -> str:
    if x.is_rational():
        return str(x.a)
    with mp.workdps(DIGITS + 20):
        return mp.nstr(x.to_mpf(), DIGITS)


def verify_and_record(name, A_ex, b_ex, s, p, source, exact, extra=None):
    """A_ex/b_ex: Q21 matrices when exact else decimal strings."""
    t0 = time.time()
    rec: dict = {"name": name, "s": s, "p": p}
    if exact:
        p_exact = exact_classical_order(A_ex, b_ex, 8)
        assert p_exact >= p, f"{name}: EXACT classical order is {p_exact}, expected {p}"
        A = [[q21_to_str(A_ex[i][j]) for j in range(s)] for i in range(s)]
        b = [q21_to_str(v) for v in b_ex]
        field = "Q" if all(v.is_rational() for row in A_ex for v in row) and all(
            v.is_rational() for v in b_ex) else "Q(sqrt21)"
        rec["exact_order_over_field"] = p_exact
        rec["coefficient_field"] = field
        if field != "Q":
            rec["A_exact"] = [[A_ex[i][j].exact_str() for j in range(i)] for i in range(s)]
            rec["b_exact"] = [v.exact_str() for v in b_ex]
    else:
        A, b = A_ex, b_ex
        rec["coefficient_field"] = "R (decimal)"
    ev = evaluate_bseries_mpmath(A, b, max_order=8, dps=DPS)
    cl = {int(r): ev["classical_max_by_order"][r] for r in ev["classical_max_by_order"]}
    pp = {int(r): ev["pep_max_by_order"][r] for r in ev["pep_max_by_order"]}
    res = max(cl[r] for r in range(1, p + 1))
    tol = 1e-30 if (exact or (extra or {}).get("refined")) else 1e-14
    assert res < tol, f"{name}: oracle classical residual {res} up to order {p}"
    p_or, q_or = detect_orders(ev, tol=tol)
    st = ev["stability"]
    rec.update(
        {
            "q": q_or,
            "oracle_classical_order": p_or,
            "oracle_pep_order": q_or,
            "oracle_max_classical_residual_upto_p": res,
            "oracle_max_pep_residual_upto_q": max(pp[r] for r in range(1, q_or + 1)),
            "oracle_classical_max_by_order": cl,
            "oracle_pep_max_by_order": pp,
            "max_abs_A": ev["max_abs_A"],
            "max_abs_b": ev["max_abs_b"],
            "max_coeff": max(ev["max_abs_A"], ev["max_abs_b"]),
            "I_stab": st["I_stab"],
            "I_stab_per_s": st["I_stab_per_stage"],
            "R_stab_per_s": st["R_stab_per_stage"],
            "source": source,
            "A": A,
            "b": b,
        }
    )
    if extra:
        rec.update(extra)
    print(
        f"  [OK] {name:28s} s={s:2d} p={p_or} q={q_or} "
        f"exact={'yes(p=%d)' % rec['exact_order_over_field'] if exact else 'decimal':10s} "
        f"res={res:.1e} next_cl={cl.get(p + 1, float('nan')):.1e} "
        f"max|A,b|={rec['max_coeff']:8.3f} I/s={rec['I_stab_per_s']:.3f} ({time.time()-t0:.1f}s)",
        flush=True,
    )
    return rec


def crosscheck_vern(name: str, struct: str, A, b, src: str):
    """Compare a tableau with the independent transcription in OrdinaryDiffEq.jl."""
    m = re.search(rf"^(?:@fold )?function {struct}\(::Type\{{T\}}, ::Type\{{T2\}}\) where.*?$", src, re.M)
    body = src[m.end():]
    body = body[: re.search(r"^end\s*$", body, re.M).start()]
    n = 0
    for st in split_statements(body):
        mm = re.match(r"^\s*(a|b)(\d+)\s*=\s*convert\(\s*T,\s*(.*)\)\s*$", st, re.S)
        if not mm:
            continue
        val = parse_scalar(mm[3].strip().rstrip(","))
        d = mm[2]
        if mm[1] == "a":
            half = 2
            i, j = int(d[:half]), int(d[half:])
            ref = A[i - 1][j - 1]
        else:
            ref = b[int(d) - 1]
        assert (val - ref).is_zero(), f"{name}: mismatch at {mm[1]}{d}"
        n += 1
    print(f"  [XCHK] {name}: {n} coefficients identical in OrdinaryDiffEq.jl {struct}")
    return n


def main():
    assert verify_lock(), "Referee SHA-256 lock check failed!"
    src = (SRC / "ode_tableaus.jl").read_text(encoding="utf-8")
    vsrc = (SRC / "verner_tableaus.jl").read_text(encoding="utf-8")
    recs: Dict[str, dict] = {}

    print("Order 7:")
    rows, bq = BUTCHER97_RATIONAL
    A = [[Q21(Fraction(rows[i][j])) if j < len(rows[i]) else Q21(0) for j in range(9)] for i in range(9)]
    b = [Q21(Fraction(v)) for v in bq]
    recs["Butcher97_rational"] = verify_and_record(
        "Butcher97_rational", A, b, 9, 7,
        "J.C. Butcher, Numerical Methods for Ordinary Differential Equations, 9-stage order 7 (rational)", True)
    A, b, c = butcher97_sqrt21()
    recs["Butcher97_sqrt21"] = verify_and_record(
        "Butcher97_sqrt21", A, b, 9, 7,
        "J.C. Butcher 9-stage order 7 with Lobatto nodes, sqrt(21) (constructButcher7, DiffEqDevTools.jl)", True)

    for key, fn, s, p, cite in JULIA_METHODS:
        if p == 8 and "CooperVerner8a" == key:
            print("Order 8:")
        A, b, c = extract_tableau(src, fn)
        assert len(b) == s, f"{key}: s={len(b)} expected {s}"
        extra = {"transcribed_from": f"DiffEqDevTools.jl {fn}"}
        if key == "Vern7":
            extra["crosschecked_coefficients"] = crosscheck_vern(key, "Vern7Tableau", A, b, vsrc)
        if key == "Vern8":
            extra["crosschecked_coefficients"] = crosscheck_vern(key, "Vern8Tableau", A, b, vsrc)
        recs[key] = verify_and_record(key, A, b, s, p, cite, True, extra)

    Ad, bd, vals = parse_dop853()
    # cross-check with scipy's independent transcription
    from scipy.integrate._ivp import dop853_coefficients as D

    for i in range(12):
        assert abs(float(mp.mpf(bd[i])) - float(D.B[i])) < 1e-15
        for j in range(12):
            assert abs(float(mp.mpf(Ad[i][j])) - float(D.A[i, j])) < 1e-14, (i, j)
    print("  [XCHK] DOP853: Hairer's Fortran == scipy dop853_coefficients")
    recs["DOP853_published"] = verify_and_record(
        "DOP853_published", Ad, bd, 12, 8,
        "E. Hairer, S.P. Norsett, G. Wanner, Solving ODEs I, DOP853 (published 30-digit decimals)", False)
    Ar, br, hist = refine_on_support(Ad, bd, 8)
    dmax = max(
        [abs(mp.mpf(Ar[i][j]) - mp.mpf(Ad[i][j])) for i in range(12) for j in range(12)]
        + [abs(mp.mpf(br[i]) - mp.mpf(bd[i])) for i in range(12)]
    )
    recs["DOP853"] = verify_and_record(
        "DOP853", Ar, br, 12, 8,
        "DOP853 refined from the published 30 digits to 90 digits on the published sparsity pattern", False,
        {"refined": True, "refinement_residuals": hist, "max_change_vs_published": float(dmax)})

    assert verify_lock(), "Referee SHA-256 lock check failed!"
    OUT.parent.mkdir(parents=True, exist_ok=True)
    doc = {
        "description": "Verified classical explicit RK baselines of order 7 and 8. A, b are exact "
                       "rational strings or >= 30-digit decimals accepted by referee/oracle.py.",
        "verified_with": "referee/oracle.py evaluate_bseries_mpmath (dps=80) + exact arithmetic over Q / Q(sqrt21)",
        "generated_by": "solvers/homotopy/build_baselines.py",
        "methods": recs,
    }
    OUT.write_text(json.dumps(doc, indent=1), encoding="utf-8")
    print(f"wrote {OUT} with {len(recs)} methods")


if __name__ == "__main__":
    main()

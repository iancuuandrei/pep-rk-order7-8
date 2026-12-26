"""Common helpers for the manuscript: read-only access to the stored tableaux, rooted and free trees,
the free-tree functional E(T), stability polynomials, and the interval certificates.

Nothing outside the directory of this file is written.
"""

from __future__ import annotations

import json
import re
import sys
from functools import lru_cache
from pathlib import Path

sys.dont_write_bytecode = True  # never create __pycache__ inside referee/

import mpmath as mp
import numpy as np

PAPER = Path(__file__).resolve().parent
ROOT = PAPER.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from referee import oracle  # noqa: E402
from referee.published_methods import PUBLISHED_METHODS  # noqa: E402

DPS = 80
SLOT = "best_stability"  # the tableau of each class that is used in benchmarks/run_benchmarks.py

FLAGSHIPS = ["PEP(6,2,7)", "PEP(8,4,7)", "PEP(8,5,7)", "PEP(8,2,8)", "PEP(10,4,8)", "PEP(11,4,8)"]


def read_json(rel: str):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


# ----------------------------------------------------------------------------------------------------------------
# Tableaux
# ----------------------------------------------------------------------------------------------------------------

def num(x) -> mp.mpf:
    """Decimal string, float or 'p/q' -> mpf."""
    x = str(x)
    if "/" in x:
        n, d = x.split("/")
        return mp.mpf(n) / mp.mpf(d)
    return mp.mpf(x)


class Method:
    def __init__(self, name, s, p, q, A, b, **meta):
        self.name, self.s, self.p, self.q, self.meta = name, int(s), int(p), int(q), meta
        self.A_raw, self.b_raw = A, b

    def mp(self):
        s = self.s
        A = [[num(self.A_raw[i][j]) if j < i else mp.mpf(0) for j in range(s)] for i in range(s)]
        return A, [num(x) for x in self.b_raw]

    def f64(self):
        A, b = self.mp()
        return np.array([[float(x) for x in r] for r in A]), np.array([float(x) for x in b])

    def full_strings(self):
        s = self.s
        return [[str(self.A_raw[i][j]) if j < i else "0" for j in range(s)] for i in range(s)], [str(x) for x in self.b_raw]


def catalog():
    return read_json("results/PEP_CHAMPIONS_CATALOG.json")["champions_by_family"]


def new_method(family: str, slot: str = SLOT) -> Method:
    meta = catalog()[family][slot]
    fpath = Path(meta["file"])
    if not fpath.is_absolute():
        fpath = ROOT / fpath
    rec = json.loads(fpath.read_text(encoding="utf-8"))
    return Method(family, rec["s"], rec["p"], rec["q"], rec["A"], rec["b"],
                  notes=rec.get("notes", ""), **{k: v for k, v in meta.items() if k not in ("s", "p", "q")})


def baseline(name: str) -> Method:
    m = read_json("benchmarks/baselines.json")["methods"][name]
    return Method(name, m["s"], m["p"], m["p"], m["A"], m["b"], I_stab_per_s=m["I_stab_per_s"], max_coeff=m["max_coeff"])


def published(name: str) -> Method:
    m = PUBLISHED_METHODS[name]
    return Method(name, m["s"], m["p"], m["q"], m["A"], m["b"])


def residuals(m: Method, dps: int = DPS):
    """Largest residual of the classical conditions up to p and of the PEP conditions up to q, plus the first
    condition that fails."""
    A, b = m.full_strings()
    ev = oracle.evaluate_bseries_mpmath(A, b, max_order=8, dps=dps)
    with mp.workdps(dps):
        cl = {int(k): mp.mpf(v) for k, v in ev["classical_max_by_order"].items()}
        pep = {int(k): mp.mpf(v) for k, v in ev["pep_max_by_order"].items()}
        res = max([cl[k] for k in cl if k <= m.p] + [pep[k] for k in pep if k <= m.q])
    return res, cl, pep, ev


# ----------------------------------------------------------------------------------------------------------------
# Stability on the imaginary axis
# ----------------------------------------------------------------------------------------------------------------

def stability_polynomial(m: Method):
    A, b = m.mp()
    s = m.s
    v = [mp.mpf(1)] * s
    c = [mp.mpf(1)]
    for _ in range(s):
        c.append(mp.fsum(b[i] * v[i] for i in range(s)))
        v = [mp.fsum(A[i][j] * v[j] for j in range(i)) for i in range(s)]
    return c  # R(z) = sum c_k z^k


def amplification(m: Method):
    """|R(iy)|^2 - 1 = sum_m d_m y^(2m); returns {m: d_m}."""
    c = stability_polynomial(m)
    s = m.s
    re = {k: c[k] * (-1) ** (k // 2) for k in range(0, s + 1, 2)}
    im = {k: c[k] * (-1) ** (k // 2) for k in range(1, s + 1, 2)}
    d = {}
    for part in (re, im):
        for i, x in part.items():
            for j, y in part.items():
                d[(i + j) // 2] = d.get((i + j) // 2, mp.mpf(0)) + x * y
    d[0] -= 1
    return d


def leading_amplification(m: Method, tol=mp.mpf("1e-14")):
    """First non-zero coefficient: (exponent 2m, d_m)."""
    d = amplification(m)
    for k in sorted(d):
        if abs(d[k]) > tol:
            return 2 * k, d[k]
    return None, mp.mpf(0)


# ----------------------------------------------------------------------------------------------------------------
# Trees.  A rooted tree is the sorted tuple of its branches; the single vertex is ().
# ----------------------------------------------------------------------------------------------------------------

LEAF = ()


def size(t) -> int:
    return 1 + sum(size(x) for x in t)


def join(*branches):
    return tuple(sorted(branches, key=lambda t: (size(t), t)))


@lru_cache(None)
def rooted_trees(n: int):
    """All rooted trees with n vertices."""
    if n == 1:
        return (LEAF,)
    out = set()

    def rec(rest, bound, acc):
        if rest == 0:
            out.add(join(*acc))
            return
        for k in range(min(rest, bound), 0, -1):
            for t in rooted_trees(k):
                rec(rest - k, k, acc + [t])

    rec(n - 1, n - 1, [])
    return tuple(sorted(out))


def rootings(t):
    """The list of (distance from the root of t, branches at v) over all vertices v of t."""
    out = []

    def rec(node, up, dist):
        out.append((dist, node if up is None else join(*node, up)))
        for i, ch in enumerate(node):
            rest = node[:i] + node[i + 1:]
            rec(ch, join(*rest, *(() if up is None else (up,))), dist + 1)

    rec(t, None, 0)
    return out


@lru_cache(None)
def free_trees(n: int):
    """One rooted representative for every free tree with n vertices, and whether the tree is superfluous."""
    seen, reps = set(), []
    for t in rooted_trees(n):
        if t in seen:
            continue
        rs = rootings(t)
        seen.update(r for _, r in rs)
        superfluous = any(r == t and d % 2 == 1 for d, r in rs)
        reps.append((t, superfluous))
    return tuple(reps)


def is_star(t) -> bool:
    return any(all(x == LEAF for x in r) for _, r in rootings(t))


def has_pendant_path(t) -> bool:
    """True if some vertex of degree 2 is adjacent to a leaf."""
    for _, r in rootings(t):
        if len(r) == 1 and len(r[0]) == 1:  # v is a leaf, its neighbour has one further neighbour
            return True
    return False


class Weights:
    """Elementary weights phi(tau), u(tau), and the vectors w(tau), G(tau) of a tableau (list of lists of mpf)."""

    def __init__(self, A, b):
        self.A, self.b, self.s = A, b, len(b)
        self._phi, self._w = {}, {}

    def mulA(self, v):
        return [mp.fsum(a * x for a, x in zip(row, v)) for row in self.A]

    def mulAT(self, v):
        return [mp.fsum(self.A[i][j] * v[i] for i in range(self.s)) for j in range(self.s)]

    def dot(self, v, w):
        return mp.fsum(x * y for x, y in zip(v, w))

    def phi(self, t):
        if t not in self._phi:
            v = [mp.mpf(1)] * self.s
            for br in t:
                v = [x * y for x, y in zip(v, self.mulA(self.phi(br)))]
            self._phi[t] = v
        return self._phi[t]

    def u(self, t):
        return self.dot(self.b, self.phi(t))

    def pi(self, t):
        return mp.fprod(self.u(x) for x in t)

    def w(self, t):
        if t not in self._w:
            tot = [mp.mpf(0)] * self.s
            for i, br in enumerate(t):
                v = self.G(br)
                for j, other in enumerate(t):
                    if j != i:
                        v = [x * y for x, y in zip(v, self.mulA(self.phi(other)))]
                tot = [x + y for x, y in zip(tot, v)]
            self._w[t] = tot
        return self._w[t]

    def G(self, t):
        p = self.pi(t)
        aw = self.mulAT(self.w(t))
        return [p * x - y for x, y in zip(self.b, aw)]

    def E(self, t):
        """The free-tree functional, with the signs relative to the root of t."""
        return mp.fsum((-1) ** d * mp.fprod(self.u(x) for x in r) for d, r in rootings(t))


# ----------------------------------------------------------------------------------------------------------------
# Interval certificates checked by the Lean kernel
# ----------------------------------------------------------------------------------------------------------------

LEAN = ROOT / "lean_proofs"


def _bracket(text: str, start: int) -> str:
    depth = 0
    for i in range(start, len(text)):
        if text[i] == "[":
            depth += 1
        elif text[i] == "]":
            depth -= 1
            if depth == 0:
                return text[start:i + 1]
    raise ValueError("unbalanced brackets")


def _rows(block: str):
    rows, depth, cur = [], 0, None
    for i, ch in enumerate(block):
        if ch == "[":
            depth += 1
            if depth == 2:
                cur = i + 1
        elif ch == "]":
            if depth == 2:
                rows.append(block[cur:i])
            depth -= 1
    return rows


def lean_certificates():
    """Parse the certificate files.  A certificate counts as compiled if its .olean file is not older than the source
    and the audit module, which imports it, was compiled afterwards."""
    out = {}
    cdir = LEAN / "PepRK" / "Certs"
    odir = LEAN / ".lake" / "build" / "lib" / "lean" / "PepRK"
    audit_src = (LEAN / "PepRK" / "Audit.lean").read_text(encoding="utf-8")
    audit_olean = odir / "Audit.olean"
    for f in sorted(cdir.glob("*.lean")):
        txt = f.read_text(encoding="utf-8")
        m = re.search(r"(KrawczykCert|RelCert)\s+(\d+)\s+(\d+)\s+(\d+)\s+where", txt)
        P = re.search(r"\bP\s*:=\s*(\d+)", txt)
        zpos, apos, bpos, dpos = (re.search(rf"^\s*{k}\s*:=\s*", txt, re.M) for k in ("z", "A", "b", "Δ"))
        if not (m and P and zpos and apos and bpos and dpos) or "theorem exists_method" not in txt:
            continue
        kind = m.group(1)
        s, p, q = map(int, m.groups()[1:])
        z = [int(x) for x in re.findall(r"-?\d+", _bracket(txt, zpos.end()))]
        delta = int(re.match(r"\d+", txt[dpos.end():]).group())

        def entries(chunk):
            r = []
            for kind_e, val in re.findall(r"\b([fv])\s*\(?\s*(-?\d+)\s*\)?", chunk):
                r.append(int(val) if kind_e == "f" else z[int(val)])
            return r

        A = [entries(r) for r in _rows(_bracket(txt, apos.end()))]
        b = entries(_bracket(txt, bpos.end()))
        assert len(b) == s and [len(r) for r in A] == list(range(s)), f.name
        ol = odir / "Certs" / (f.stem + ".olean")
        compiled = (ol.exists() and ol.stat().st_mtime >= f.stat().st_mtime and "sorry" not in txt
                    and "native_decide" not in txt)
        audited = (compiled and audit_olean.exists() and audit_olean.stat().st_mtime >= ol.stat().st_mtime
                   and f"PepRK.Certs.{f.stem}.exists_method" in audit_src)
        out[f.stem] = dict(s=s, p=p, q=q, P=int(P.group(1)), A=A, b=b, delta=delta, compiled=compiled, audited=audited,
                           kind=kind, deformed="DeformedC2D1 A b" in txt, other_gauge="in the gauge" in txt,
                           exact_cl="¬ HasOrder A b" in txt, exact_pep="¬ HasEnergyOrder A b" in txt)
    return out


def lean_distance(m: Method, cert) -> mp.mpf:
    """Largest difference between the tableau and the centre of the certificate."""
    if (m.s, m.q) != (cert["s"], cert["q"]):
        return mp.inf
    with mp.workdps(DPS):
        A, b = m.mp()
        unit = mp.mpf(2) ** (-cert["P"])
        d = [abs(b[i] - cert["b"][i] * unit) for i in range(m.s)]
        d += [abs(A[i][j] - cert["A"][i][j] * unit) for i in range(m.s) for j in range(i)]
        return max(d)


def sci(x, digits=1) -> str:
    """LaTeX scientific notation without math delimiters."""
    x = mp.mpf(x)
    if x == 0:
        return "0"
    e = int(mp.floor(mp.log10(abs(x))))
    m = mp.nstr(x / mp.mpf(10) ** e, digits + 1, strip_zeros=False)
    if abs(mp.mpf(m)) >= 10:
        e += 1
        m = mp.nstr(x / mp.mpf(10) ** e, digits + 1, strip_zeros=False)
    return rf"{m}\cdot 10^{{{e}}}"

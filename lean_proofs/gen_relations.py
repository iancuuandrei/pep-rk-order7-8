"""From free trees to the rows of the referee's annihilator tables: writes PepRK/RelData.lean.

Nothing in the output is trusted: the Lean kernel verifies all identities (PepRK/BridgeCheck.lean).

Notation: E(T) is the free-tree functional of PepRK/FreeTree.lean; E(x,y) = E(T) for the free tree T that is obtained by
merging the roots of the rooted trees x and y; rooted trees are given by their index in the referee's table.

  bridge2, bridge3   for methods of classical order p = 2, 3: every row of the referee's annihilator table, applied to the
                     modified vector field v, as c E(x,y) + sum of (polynomial in v) * (earlier rows)
"""
from __future__ import annotations

from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

from gen_cert import ANN, CHILDREN, ORDER, SIGMA, TERMS

HERE = Path(__file__).resolve().parent
OUT = HERE / "PepRK" / "RelData.lean"

# --- rooted trees as sorted nested tuples of children ------------------------------------------------------------------


@lru_cache(None)
def tree(i: int) -> tuple:
    return tuple(sorted(tree(c) for c in CHILDREN[i]))


INDEX = {tree(i): i for i in range(200)}


def srt(t) -> tuple:
    return tuple(sorted(srt(c) for c in t))


def size(t) -> int:
    return 1 + sum(size(c) for c in t)


@lru_cache(None)
def trees_of(n: int) -> tuple:
    return tuple(tree(i) for i in range(200) if ORDER[i] == n)


def forests(n: int) -> set:
    out = set()

    def go(rem, mx, cur):
        if rem == 0:
            out.add(tuple(sorted(cur)))
            return
        for k in range(1, min(rem, mx) + 1):
            for t in trees_of(k):
                go(rem - k, k, cur + [t])
    go(n, n, [])
    return out


def rerootings(t) -> list:
    """All rooted forms of the free tree, with the parity of the distance from the original root."""
    out = []

    def go(ch, up, par):
        ups = (up,) if up is not None else ()
        out.append((srt(tuple(ch) + ups), par))
        for i, c in enumerate(ch):
            go(c, srt(tuple(ch[:i]) + tuple(ch[i + 1:]) + ups), par ^ 1)
    go(t, None, 0)
    return out


def canon(t):
    """Smallest rooted form of the free tree, sign, and whether the free tree is superfluous, i.e. E(T) = -E(T)."""
    r = rerootings(t)
    m = min(x for x, _ in r)
    ps = {p for x, p in r if x == m}
    return m, (-1 if min(ps) else 1), len(ps) == 2


def split(t):
    """T as a product x*y of two rooted trees of similar size: (x, y, sign relative to the root of t)."""
    best = None
    for r, par in rerootings(t):
        m = len(r)
        for mask in range(1 << max(0, m - 1)):
            lft = tuple(r[i] for i in range(m) if i < m - 1 and mask >> i & 1)
            rgt = tuple(r[i] for i in range(m) if not (i < m - 1 and mask >> i & 1))
            k = max(size(lft), size(rgt))
            if k <= 8 and (best is None or k < best[0]):
                best = (k, srt(lft), srt(rgt), -1 if par else 1)
    return best[1:]


def branches(x, y):
    """Signed branch lists of E(x,y), as `epairT` in PepRK/FreeTree.lean."""
    out = [(1, list(x) + list(y))]

    def half(sg, cs, ups):
        cs, ups = list(cs), list(ups)
        while cs:
            c = cs.pop(0)
            up = tuple(cs + ups)
            out.append((sg, [up] + list(c)))
            half(-sg, c, [up])
            ups = [c] + ups
    half(-1, x, y)
    half(-1, y, x)
    return out


# --- polynomials: {sorted tuple of atoms: Fraction} --------------------------------------------------------------------


def padd(a: dict, b: dict, r=1) -> dict:
    a = dict(a)
    for k, c in b.items():
        x = a.get(k, 0) + r * c
        if x:
            a[k] = x
        else:
            a.pop(k, None)
    return a


def pmul(a: dict, b: dict) -> dict:
    out: dict = {}
    for m, c in a.items():
        for n, d in b.items():
            k = tuple(sorted(m + n))
            x = out.get(k, 0) + c * d
            if x:
                out[k] = x
            else:
                out.pop(k, None)
    return out


def pair_poly(x, y, val) -> dict:
    f: dict = {}
    for sg, br in branches(x, y):
        m = {(): Q(sg)}
        for t in br:
            m = pmul(m, val(INDEX[srt(t)]))
        f = padd(f, m)
    return f


def val_v(p):
    @lru_cache(None)
    def val(i):
        a = {(): Q(1)} if i == 0 else ({} if ORDER[i] <= p else {(i,): Q(1)})
        for c, fs in TERMS[i]:
            fs = [(j, k) for j, k in fs if j]
            if all(ORDER[j] > p for j, _ in fs):
                a = padd(a, {tuple(sorted(j for j, k in fs for _ in range(k))): c})
        return a
    return val


# --- the bridge between E(T) and the rows ------------------------------------------------------------------------------


def free_trees(p, q):
    """[(order, x, y)] for all free trees T with p + 2, ..., q + 1 vertices that are not superfluous."""
    out = []
    for n in range(p + 2, q + 2):
        ts = trees_of(n) if n <= 8 else {srt(f) for f in forests(n - 1)}
        for t in sorted({canon(t)[0] for t in ts}):
            if not canon(t)[2]:
                x, y, _ = split(t)
                out.append((n - 1, x, y))
    return out


def bridge(p, q):
    val = val_v(p)
    pos = lambda k: (sum(ORDER[i] for i in k), k)
    steps, done = [], []
    todo = free_trees(p, q)
    for r in range(p + 1, q + 1):
        rows = [{(i,): Q(c, SIGMA[i]) for i, c in w} for w in ANN[r]]
        ts = [(x, y, pair_poly(x, y, val)) for n, x, y in todo if n == r]
        # generators: E(T) with |T| = r + 1, and (monomial) * (row of lower order)
        piv = []

        def red(v, c):
            v, c = dict(v), dict(c)
            for k, w, cw in piv:
                x = v.get(k)
                if x:
                    v, c = padd(v, w, -x), padd(c, cw, -x)
            return v, c

        def insert(name, vec):
            v, c = red(vec, {name: Q(1)})
            if v:
                k = max(v, key=pos)
                piv.append((k, {a: x / v[k] for a, x in v.items()}, {a: x / v[k] for a, x in c.items()}))
        for (r1, k1, row) in done:
            insert(("R", r1, k1, ()), row)
        for (r1, k1, row) in done:
            for j in range(200):
                if ORDER[j] > p and ORDER[j] + r1 <= r:
                    insert(("R", r1, k1, (j,)), pmul(row, {(j,): Q(1)}))
        for a, (x, y, e) in enumerate(ts):
            insert(("E", a), e)
        for k, row in enumerate(rows):
            v, c = red(row, {})
            assert not v
            es = [(n, -x) for n, x in c.items() if n[0] == "E"]
            assert len(es) == 1
            low: dict = {}
            for n, x in c.items():
                if n[0] == "R":
                    low.setdefault((n[1], n[2]), {})[n[3]] = -x
            (_, a), cf = es[0]
            steps.append((r, k, ts[a][0], ts[a][1], cf, low))
        done += [(r, k, row) for k, row in enumerate(rows)]
    return steps


# --- output ------------------------------------------------------------------------------------------------------------


def rat(x: Q) -> str:
    s = str(abs(x.numerator)) if x.denominator == 1 else f"{abs(x.numerator)}/{x.denominator}"
    return s if x > 0 else f"-{s}"


def poly(a: dict) -> str:
    return "[" + ", ".join(f"([{', '.join(map(str, k))}], {rat(c)})" for k, c in sorted(a.items())) + "]"


def wrap(prefix: str, items: list[str], suffix: str, indent: int, width=118) -> str:
    lines, cur = [], prefix
    for k, it in enumerate(items):
        piece = it + (", " if k + 1 < len(items) else suffix)
        if len(cur) + len(piece.rstrip()) > width and cur.strip():
            lines.append(cur.rstrip())
            cur = " " * indent
        cur += piece
    if not items:
        cur += suffix
    lines.append(cur.rstrip())
    return "\n".join(lines)


def main() -> None:
    L = ["import PepRK.Poly", "/-!", "# Free trees and annihilator rows (generated by `gen_relations.py`, do not edit)", "",
         "The tables are verified by the Lean kernel in `PepRK/BridgeCheck.lean`.", "-/", "",
         "namespace PepRK.RelData", "",
         "/-- The row number `k` of order `r` of the referee's annihilator table, evaluated at the modified vector field, is",
         "`c E(x,y)` plus the sum of the earlier rows `(r', k')` with polynomial multipliers. -/", "structure BStep where",
         "  r : Nat", "  k : Nat", "  x : Nat", "  y : Nat", "  c : Rat", "  low : List (Nat × Nat × Poly)", ""]
    for p, q in [(2, 8), (3, 8)]:
        steps = bridge(p, q)
        chunks = []
        for r in range(p + 1, q + 1):
            sel = [s for s in steps if s[0] == r]
            for a in range(0, len(sel), 16):
                nm = f"bridge{p}_{r}" + (f"_{a // 16}" if len(sel) > 16 else "")
                chunks.append(nm)
                L.append(f"/-- Classical order {p}: rows of order {r}. -/")
                L.append(f"def {nm} : List BStep := [")
                rows = []
                for (rr, k, x, y, c, low) in sel[a:a + 16]:
                    rows.append(wrap(f"  ⟨{rr}, {k}, {INDEX[x]}, {INDEX[y]}, {rat(c)}, [",
                                     [f"({r1}, {k1}, {poly(m)})" for (r1, k1), m in sorted(low.items())], "]⟩", 4))
                L.append(",\n".join(rows) + "]")
                L.append("")
        L += [f"/-- All rows of the orders {p + 1}, …, {q}, for methods of classical order {p}. -/", f"def bridge{p} : List BStep :=",
              wrap("  ", [" ++ ".join(chunks)], "", 4), ""]
        print(f"p = {p}: {len(steps)} rows")
    L += ["end PepRK.RelData", ""]
    OUT.write_text("\n".join(L), encoding="utf-8", newline="\n")
    print("wrote", OUT, OUT.stat().st_size, "bytes")


if __name__ == "__main__":
    main()

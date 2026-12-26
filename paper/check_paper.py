"""Consistency check of the manuscript.

    python check_paper.py            compile the paper (if a TeX engine is found) and run all checks
    python check_paper.py --no-tex   skip the compilation, use the log file of the last run

The script tests
  1. files:        figures exist, PDF figures are vector graphics, all \\input files exist;
  2. references:   every \\ref, \\eqref, \\cite and \\val key resolves, labels are unique;
  3. tableaux:     the coefficients printed in the appendix are read back from the .tex files and satisfy the order
                   conditions, both with referee/oracle.py and with the independent functional E(T) of pep_data.py;
  4. statements:   the identities in the theorems, the examples, and the numbers typed by hand in the text;
  5. integrity:    referee/LOCK.sha256;
  6. TeX:          compilation, undefined references or citations, overfull boxes.
The exit code is 0 only if every check passes.  Files are written only to the directory of this script.
"""

from __future__ import annotations

import json
import os
import random
import re
import shutil
import struct
import subprocess
import sys
from fractions import Fraction as Fr
from math import comb, prod

from pep_data import (FLAGSHIPS, LEAF, PAPER, ROOT, Method, Weights, catalog, free_trees, has_pendant_path, is_star,
                      join, leading_amplification, lean_certificates, lean_distance, new_method, oracle, published, read_json, residuals, rooted_trees,
                      rootings, stability_polynomial)
import mpmath as mp

TEX = PAPER / "pep_order7_8.tex"
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(("ok    " if ok else "FAIL  ") + name + (f"   [{detail}]" if detail else ""), flush=True)
    return ok


def strip_comments(t):
    return re.sub(r"(?<!\\)%.*", "", t)


SOURCE = strip_comments(TEX.read_text(encoding="utf-8"))
INPUTS = re.findall(r"\\input\{([^}]*)\}", SOURCE)
TABLES = {i: (PAPER / (i + ".tex")) for i in INPUTS}
FULL = SOURCE + "\n".join(strip_comments(p.read_text(encoding="utf-8")) for p in TABLES.values() if p.exists())
VALUES = dict(re.findall(r"v@(.*?)\\endcsname\{(.*)\}", (PAPER / "tables/values.tex").read_text(encoding="utf-8")))


def value(key):
    """A number from tables/values.tex."""
    m = re.fullmatch(r"([-+]?[\d.]+)(?:\\cdot 10\^\{(-?\d+)\})?", VALUES[key].replace(r"\,", ""))
    return mp.mpf(m[1]) * mp.mpf(10) ** int(m[2] or 0)


# --------------------------------------------------------------------------------------------------- 1. files

def files():
    figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", SOURCE)
    check("four figures are used", len(set(figs)) == 4, ", ".join(sorted(figs)))
    for f in sorted(set(figs)):
        pdf, png = PAPER / "figures" / (f + ".pdf"), PAPER / "figures" / (f + ".png")
        ok = pdf.exists() and png.exists()
        detail = "missing"
        if ok:
            data, img = pdf.read_bytes(), png.read_bytes()
            w, h = struct.unpack(">II", img[16:24])
            ok = data[:5] == b"%PDF-" and len(data) > 5000 and img[:8] == b"\x89PNG\r\n\x1a\n" and w >= 1800 \
                and b"/Subtype /Image" not in data
            detail = f"pdf {len(data) // 1024} kB, vector; png {w}x{h}"
        check(f"figure {f}", ok, detail)
    missing = [i for i, p in TABLES.items() if not p.exists() or p.stat().st_size == 0]
    check("all \\input files exist", not missing, f"{len(TABLES)} files" if not missing else str(missing))


# ---------------------------------------------------------------------------------------------- 2. references

def references():
    labels = re.findall(r"\\label\{([^}]*)\}", FULL)
    dup = sorted({x for x in labels if labels.count(x) > 1})
    check("labels are unique", not dup, f"{len(labels)} labels" if not dup else str(dup))
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", FULL))
    check("\\ref and \\eqref resolve", refs <= set(labels), f"{len(refs)} keys, unresolved: {sorted(refs - set(labels))}")
    floats = {x for x in labels if x.startswith(("tab:", "fig:"))}
    ranges = {"tab:847", "tab:857", "tab:828", "tab:1048"}  # inside the range Tables 627--1148
    check("every table and figure is referred to", floats - refs <= ranges, str(sorted(floats - refs - ranges)))
    bib = (PAPER / "references.bib").read_text(encoding="utf-8")
    keys = re.findall(r"@\w+\{([^,\s]+),", bib)
    cites = {k.strip() for c in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", FULL) for k in c.split(",")}
    check("bibliography keys are unique", len(keys) == len(set(keys)), f"{len(keys)} entries")
    check("\\cite resolves", cites <= set(keys), f"{len(cites)} cited, unresolved: {sorted(cites - set(keys))}")
    check("every bibliography entry is cited", set(keys) <= cites, f"not cited: {sorted(set(keys) - cites)}")
    vals = set(re.findall(r"\\val\{([^}]*)\}", FULL)) - {"#1"}
    check("\\val resolves", vals <= set(VALUES), f"{len(vals)} keys, unresolved: {sorted(vals - set(VALUES))}")
    opened, closed = re.findall(r"\\begin\{(\w+\*?)\}", FULL), re.findall(r"\\end\{(\w+\*?)\}", FULL)
    check("environments are balanced", sorted(opened) == sorted(closed), f"{len(opened)}")
    stated = len(re.findall(r"\\begin\{(?:theorem|lemma|proposition|corollary)\}", SOURCE))
    proofs = SOURCE.count(r"\begin{proof}")
    check("every theorem, lemma, proposition and corollary has a proof", stated == proofs, f"{stated} statements, {proofs} proofs")


def wording():
    bad = r"shinka|alphaevolve|astra|neon|\bopus\b|\belo\b|ucb1|island|arena|champion|breakthrough|comprehensive|delve|leverag|" \
          r"goldmine|state-of-the-art|cutting-edge|paradigm|seamless|groundbreaking|\bcrucial|pivotal|showcas|underscor"
    hits = [m.group() for m in re.finditer(bad, SOURCE, re.I)]
    check("no project jargon or promotional words", not hits, str(hits))
    placeholders = re.findall(r"\[(?:Author|To be completed|The authors)[^\]]*\]", SOURCE)
    check("author, disclosure and repository URL are filled in",
          not placeholders and "Andrei Iancu" in SOURCE and "https://github.com/iancuuandrei/pep-rk-order7-8" in SOURCE,
          "placeholders: " + str(placeholders) if placeholders else "Andrei Iancu + GitHub URL")


# ------------------------------------------------------------------------------------------------ 3. tableaux

def printed_tableau(family):
    s, p, q = map(int, re.findall(r"\d+", family))
    text = (PAPER / f"tables/butcher_{s}_{p}_{q}.tex").read_text(encoding="utf-8")
    A, b, c = [["0"] * s for _ in range(s)], ["0"] * s, ["0"] * s
    for sym, idx, x, e in re.findall(r"\$([abc])_\{([\d,]+)\}\$ & \$(-?[\d.]+)(?:\\cdot 10\^\{(-?\d+)\})?\$", text):
        x = x + (f"e{e}" if e else "")
        k = [int(i) - 1 for i in idx.split(",")]
        if sym == "a":
            assert k[0] > k[1]
            A[k[0]][k[1]] = x
        else:
            (b if sym == "b" else c)[k[0]] = x
    return Method(family, s, p, q, A, b), c


def tableaux():
    worst = 0
    for fam in FLAGSHIPS:
        m, c = printed_tableau(fam)
        res, cl, pep, _ = residuals(m)
        A, b = m.mp()
        node = max(abs(mp.fsum(A[i]) - mp.mpf(c[i])) for i in range(m.s))
        W = Weights(A, b)
        e = max(abs(W.E(t)) for n in range(3, m.q + 2) for t, _ in free_trees(n))
        A0, b0 = new_method(fam).mp()
        diff = max([abs(x - y) for x, y in zip(b, b0)] + [abs(A[i][j] - A0[i][j]) for i in range(m.s) for j in range(i)])
        worst = max(worst, res)
        nxt = cl[m.p + 1]
        check(f"printed tableau {fam}", res < 1e-15 and e < 1e-15 and node < mp.mpf(10) ** -23 and nxt > 1e-8,
              f"oracle {mp.nstr(res, 2)}, max|E(T)| {mp.nstr(e, 2)}, nodes {mp.nstr(node, 2)}, order p+1 defect {mp.nstr(nxt, 2)}, "
              f"stored tableau {mp.nstr(diff, 2)}")
        # the same with 17 significant digits, i.e. what a user of double precision copies
        cut = Method(fam, m.s, m.p, m.q, [[mp.nstr(mp.mpf(x), 17) for x in r] for r in m.A_raw], [mp.nstr(mp.mpf(x), 17) for x in m.b_raw])
        r17 = residuals(cut)[0]
        check(f"  rounded to 17 digits {fam}", r17 < 1e-15, mp.nstr(r17, 2))
    check("appendix: rounded coefficients satisfy the conditions to 1e-20", worst < 1e-20, mp.nstr(worst, 2))
    table = (PAPER / "tables/methods.tex").read_text(encoding="utf-8")
    fams = ["PEP" + x for x in re.findall(r"^(\(\d+,\d+,\d+\)) &", table, re.M)]
    check("table of methods contains every class", set(fams) == set(catalog()) and len(fams) == int(VALUES["methods"]), f"{len(fams)} rows")
    big = []
    for fam in fams:
        m = new_method(fam)
        res, cl, pep, _ = residuals(m)
        if not (res < 1e-30 and cl[m.p + 1] > 1e-8 if m.p < 8 else True):
            big.append(fam)
    check("stored tableaux: residual < 1e-30 and classical order exactly p", not big, str(big))


# ---------------------------------------------------------------------------------------------- 4. statements

def rnd(rng, lo=-1, hi=1):
    return mp.mpf(rng.randint(-10 ** 12, 10 ** 12)) / 10 ** 12 * (hi - lo) / 2 + mp.mpf(hi + lo) / 2


def random_tableau(s, rng):
    A = [[rnd(rng) if j < i else mp.mpf(0) for j in range(s)] for i in range(s)]
    b = [rnd(rng) for _ in range(s)]
    b[-1] = 1 - mp.fsum(b[:-1])
    return A, b


def weights_from_moments(c, fixed, unknown, n):
    """Solve sum b_i c_i^(k-1) = 1/k, k = 1..n, for the weights with index in unknown."""
    M, r = mp.matrix(n, n), mp.matrix(n, 1)
    for k in range(n):
        for j, i in enumerate(unknown):
            M[k, j] = c[i] ** k
        r[k] = mp.mpf(1) / (k + 1) - mp.fsum(fixed[i] * c[i] ** k for i in fixed)
    x = mp.lu_solve(M, r)
    b = dict(fixed)
    b.update({i: x[j] for j, i in enumerate(unknown)})
    return [b[i] for i in range(len(c))]


def pair_method(s, rng, c2=None, free=None):
    """The parametrisation (eq:rows), (eq:lastrow) of methods with the assumption (eq:pair)."""
    c2 = rnd(rng, 0.1, 0.8) if c2 is None else c2
    c = [mp.mpf(0), c2] + [rnd(rng, 0.1, 1) for _ in range(s - 3)] + [1 - c2 / 2]
    if free:
        c[2:s - 1] = free
    P = lambda x: x * (x - c2) / (2 * (1 - c2))
    dP = lambda x: (2 * x - c2) / (2 * (1 - c2))
    b = weights_from_moments(c, {}, list(range(s)), s) if free else \
        weights_from_moments(c, {i: rnd(rng) for i in range(3, s)}, [0, 1, 2], 3)
    A = [[mp.mpf(0)] * s for _ in range(s)]
    A[1][0] = c2
    for i in range(2, s - 1):
        for j in range(2, i):
            A[i][j] = rnd(rng)
        A[i][1] = (P(c[i]) - mp.fsum(A[i][j] * c[j] for j in range(2, i))) / c2
        A[i][0] = c[i] - mp.fsum(A[i][1:i])
    for j in range(s - 1):
        A[s - 1][j] = (b[j] * (1 - dP(c[j])) - mp.fsum(b[i] * A[i][j] for i in range(j + 1, s - 1))) / b[s - 1]
    return A, b, c, P, dP


def c2d1_method(s, rng):
    """A random explicit method with C(2) at the stages 3..s, D(1), b_2 = 0 and quadrature order 3 or more."""
    c = [mp.mpf(0)] + [rnd(rng, 0.1, 1) for _ in range(s - 2)] + [mp.mpf(1)]
    b = weights_from_moments(c, {1: mp.mpf(0), **{i: rnd(rng) for i in range(5, s)}}, [0, 2, 3, 4], 4)
    A = [[mp.mpf(0)] * s for _ in range(s)]
    A[1][0] = c[1]
    for i in range(2, s - 1):
        for j in range(2, i):
            A[i][j] = rnd(rng)
        A[i][1] = (c[i] ** 2 / 2 - mp.fsum(A[i][j] * c[j] for j in range(2, i))) / c[1]
        A[i][0] = c[i] - mp.fsum(A[i][1:i])
    for j in range(s - 1):
        A[s - 1][j] = (b[j] * (1 - c[j]) - mp.fsum(b[i] * A[i][j] for i in range(j + 1, s - 1))) / b[s - 1]
    return A, b, c


def merge(t, r):
    return join(*t, *r)


def small(*xs, tol=1e-40):
    return max(abs(x) for x in xs) < tol


def theorem_free_trees(nmax=8):
    """Theorem on free trees: for the constructed Hamiltonian H(y1) - H(0) = E(T) h^(|T|-1), in exact arithmetic."""
    rng, count = random.Random(1), 0
    s = 4
    for n in range(2, nmax + 1):
        for t, superfluous in free_trees(n):
            verts, edges = [], []  # verts[v] = list of (edge, end); end 0 = q at the tail, 1 = p at the head

            def build(node, up):
                v = len(verts)
                verts.append([] if up is None else [(up, 1)])
                for ch in node:
                    e = len(edges)
                    edges.append(e)
                    verts[v].append((e, 0))
                    build(ch, e)

            build(t, None)
            A = [[Fr(rng.randint(-9, 9), rng.randint(1, 5)) if j < i else Fr(0) for j in range(s)] for i in range(s)]
            b = [Fr(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(s - 1)]
            b.append(1 - sum(b))

            def ham(y):
                return sum(prod(y[z] for z in v) for v in verts)

            def rhs(y):
                g = {}
                for v in verts:
                    for z in v:
                        g[z] = g.get(z, 0) + prod(y[x] for x in v if x != z)
                return {(e, k): g[e, 1] if k == 0 else -g[e, 0] for e in edges for k in (0, 1)}

            K = []
            zero = {(e, k): Fr(0) for e in edges for k in (0, 1)}
            for i in range(s):
                K.append(rhs({z: sum(A[i][j] * K[j][z] for j in range(i)) for z in zero}))
            y1 = {z: sum(b[i] * K[i][z] for i in range(s)) for z in zero}

            def phi(r):
                v = [Fr(1)] * s
                for br in r:
                    x = phi(br)
                    v = [v[i] * sum(A[i][j] * x[j] for j in range(i)) for i in range(s)]
                return v

            u = lambda r: sum(x * y for x, y in zip(b, phi(r)))
            E = sum((-1) ** d * prod(u(x) for x in r) for d, r in rootings(t))
            if superfluous:
                if E != 0:
                    return check("free trees: E(T) = 0 for superfluous trees", False, str(t))
            elif ham(y1) != E:
                return check("free trees: energy of the constructed system", False, str(t))
            count += 1
    check(f"free trees with at most {nmax} vertices: H(y1) - H(y0) = E(T) h^(|T|-1) for the constructed system (exact)", True, f"{count} trees")


def theorem_relations():
    rng = random.Random(2)
    trees = [t for n in range(1, 6) for t in rooted_trees(n)]
    A, b = random_tableau(6, rng)
    W = Weights(A, b)
    err = max(abs(W.E(merge(t, r)) - (W.pi(t) * W.pi(r) - W.dot(W.w(t), W.phi(r)) - W.dot(W.w(r), W.phi(t)))) for t in trees for r in trees)
    check("Theorem (merging of roots): product formula", err < 1e-40, f"{len(trees) ** 2} pairs, {mp.nstr(err, 2)}")
    st = [W.E(join(*[LEAF] * k)) - (1 - k * mp.fsum(b[i] * mp.fsum(A[i]) ** (k - 1) for i in range(6))) for k in range(2, 9)]
    check("stars: E = 1 - k b^T c^(k-1)", small(*st))

    # the pair (eq:pair)
    ok = []
    for s in (3, 4, 6, 9):
        A, b, c, P, dP = pair_method(s, rng)
        W = Weights(A, b)
        ok += [x - y for x, y in zip(W.mulA([mp.mpf(1)] * s), c)]
        ok += [x - P(y) for x, y in zip(W.mulA(c), c)]
        ok += [x - y * (1 - dP(z)) for x, y, z in zip(W.mulAT(b), b, c)]
        p1, p2 = -c[1] / (2 * (1 - c[1])), 1 / (2 * (1 - c[1]))
        path = join(join(LEAF))
        for t in trees:
            ok.append(W.E(merge(path, t)) - p2 * W.E(merge(join(LEAF, LEAF), t)) - p1 * W.E(merge(join(LEAF), t)))
        ok.append(W.dot(b, W.mulA(c)) - mp.mpf(1) / 6 + c[1] / (12 * (1 - c[1])))
    check("deformed pair: parametrisation, replacement of pendant paths, b^T A c", small(*ok, tol=1e-35), mp.nstr(max(map(abs, ok)), 2))

    # C(2), D(1), b_2 = 0
    ok, pos = [], []
    for s in (7, 9):
        A, b, c = c2d1_method(s, rng)
        W = Weights(A, b)
        one = W.mulA([mp.mpf(1)] * s)
        ok += [x - y for x, y in zip(one, c)] + [W.mulA(c)[i] - c[i] ** 2 / 2 for i in range(2, s)]
        c2 = c[1]
        for t in trees:
            ok.append(W.E(merge(join(join(LEAF)), t)) - W.E(merge(join(LEAF, LEAF), t)) / 2 - c2 ** 2 / 2 * W.w(t)[1])
        for r in trees[1:]:
            for k in range(3):
                ok.append(W.w(join(r, *[LEAF] * k))[1] + c2 ** k * mp.fsum(A[i][1] * W.w(r)[i] for i in range(2, s)))
        # Theorem on nonnegative weights: E(r * [rho]) = c_2^4/4 sum b_i a_i2^2
        r = {join(join(LEAF)): mp.mpf(1), join(LEAF, LEAF): mp.mpf(-1) / 2}
        lhs = mp.fsum(x * y * W.E(merge(t1, join(join(LEAF, t2)))) for t1, x in r.items() for t2, y in r.items())
        pos.append(lhs - c2 ** 4 / 4 * mp.fsum(b[i] * A[i][1] ** 2 for i in range(2, s)))
        # classical order four
        u = [(join(join(LEAF)), 6), (join(LEAF, join(LEAF)), 8), (join(join(LEAF, LEAF)), 12), (join(join(join(LEAF))), 24)]
        ok += [W.u(t) - mp.mpf(1) / g for t, g in u]
    check("C(2), D(1), b_2 = 0: stage 2 term, order four", small(*ok, tol=1e-35), mp.nstr(max(map(abs, ok)), 2))
    check("nonnegative weights: E = c_2^4/4 sum b_i a_i2^2", small(*pos, tol=1e-35))


def trees_and_counts():
    rows = {}
    for line in (PAPER / "tables/conditions.tex").read_text(encoding="utf-8").splitlines():
        cells = [x.strip(" \\") for x in line.split("&")]
        if len(cells) == 7 and cells[0].isdigit():
            rows[int(cells[0])] = cells[1:]
    total, irr = 1, 0
    ok = True
    for q in range(2, 9):
        ft = free_trees(q + 1)
        sup = sum(s for _, s in ft)
        total += len(ft) - sup
        irr += sum(1 for t, s in ft if not s and not is_star(t) and not has_pendant_path(t))
        classical = sum(len(rooted_trees(k)) for k in range(1, q + 1))
        want = [classical, len(ft), sup, len(ft) - sup, total]
        ok &= [int(x) for x in rows[q][:5]] == want
        if q >= 5:
            ok &= int(rows[q][5]) == q - 3 + irr
            VALUES.setdefault(f"eq:irr:{q}", str(irr))
            ok &= int(VALUES[f"eq:irr:{q}"]) == irr
    check("table of conditions (recount of all trees)", ok, f"total {total} for q = 8, {irr} irreducible trees")
    shown = re.findall(r"\\rt(\[[\[\]]*\])\}", (PAPER / "tables/surviving.tex").read_text(encoding="utf-8"))

    def parse(txt):
        stack, cur = [], None
        for ch in txt:
            if ch == "[":
                stack.append([])
            elif ch == "]":
                node = join(*stack.pop())
                if stack:
                    stack[-1].append(node)
                else:
                    cur = node
        return cur

    canon = lambda t: min(r for _, r in rootings(t))
    drawn = {canon(parse(x)) for x in shown}
    irreducible = {canon(t) for n in range(3, 10) for t, s in free_trees(n) if not s and not is_star(t) and not has_pendant_path(t)}
    check("drawn trees are the irreducible ones", drawn == irreducible, f"{len(drawn)} drawn, {len(irreducible)} irreducible")
    text = {(int(s), int(q)): None for s, q in re.findall(r"\$\((\d+),(\d+)\)\$", re.search(r"\$\(s,q\)\$(.*?)\\\\", SOURCE)[1])}
    par = [int(x) for x in re.findall(r"\$(\d+)\$", re.search(r"parameters(.*?)\\\\", SOURCE)[1])]
    eqs = [int(x) for x in re.findall(r"\$(\d+)\$", re.search(r"\nequations(.*?)\\\\", SOURCE)[1])]
    want_p = [s - 2 + comb(s - 3, 2) + max(s - q, 0) for s, q in text]
    want_e = [max(q - s, 0) + {5: 0, 6: 2, 7: 5, 8: 14}[q] for s, q in text]
    check("table of parameters and equations", par == want_p and eqs == want_e, f"{par} / {eqs}")


def fraction_tableau(block):
    """Read a_{ij}=\\tfrac{p}{q}, b=(...)^T and c=(...)^T from a displayed formula."""
    num = r"(-?)\\tfrac(?:\{(\d+)\}\{(\d+)\}|(\d)(\d))"
    f = lambda g: Fr(int(g[1] or g[3]), int(g[2] or g[4])) * (-1 if g[0] else 1)
    a = {(int(i), int(j)): f(g) for i, j, *g in re.findall(r"a_\{(\d)(\d)\}=" + num, block)}
    vec = {k: re.search(k + r"=\\bigl\((.*?)\\bigr\)\^T", block, re.S)[1] for k in "bc"}
    parse = lambda txt: [Fr(0) if x.strip(" \\\n") == "0" else f(re.search(num, x).groups()) for x in txt.split(",")]
    b, c = parse(vec["b"]), parse(vec["c"])
    s = len(b)
    return [[a.get((i + 1, j + 1), Fr(0)) for j in range(s)] for i in range(s)], b, c


def examples():
    # rational PEP(5,2,6), exact arithmetic
    A, b, c = fraction_tableau(re.search(r"\\label\{ex:526\}(.*?)\\end\{example\}", SOURCE, re.S)[1])
    s = len(b)

    def phi(t):
        v = [Fr(1)] * s
        for br in t:
            x = phi(br)
            v = [v[i] * sum(A[i][j] * x[j] for j in range(i)) for i in range(s)]
        return v

    u = lambda t: sum(x * y for x, y in zip(b, phi(t)))
    E = lambda t: sum((-1) ** d * prod(u(x) for x in r) for d, r in rootings(t))
    zero = all(E(t) == 0 for n in range(3, 8) for t, _ in free_trees(n))
    seven = any(E(t) != 0 for t, _ in free_trees(8))
    order = u(LEAF) == 1 and u(join(LEAF)) == Fr(1, 2) and u(join(join(LEAF))) != Fr(1, 6)
    outside = sum(x > 1 or x < 0 for x in c)
    big = max([abs(x) for r in A for x in r] + [abs(x) for x in b])
    check("rational PEP(5,2,6): exact", zero and seven and order and [sum(r) for r in A] == c and outside == 2
          and abs(float(big) - float(VALUES["rational:max"])) < 0.06, f"largest coefficient {float(big):.3f}")

    # PEP(4,2,5) family
    c3 = lambda x: (6 - 25 * x + 20 * x * x) / (10 * (1 - x) * (1 - 3 * x))
    check("PEP(4,2,5): c_2 = 1/10 gives 37/63 and 19/20", c3(Fr(1, 10)) == Fr(37, 63) and 1 - Fr(1, 20) == Fr(19, 20))
    A4, b4, *_ = pair_method(4, random.Random(3), mp.mpf(1) / 4, [c3(mp.mpf(1) / 4)])
    r = residuals(Method("425", 4, 2, 5, [[mp.nstr(x, 60) for x in r] for r in A4], [mp.nstr(x, 60) for x in b4]))[0]
    check("PEP(4,2,5) family at c_2 = 1/4", r < 1e-50, mp.nstr(r, 2))

    # the published methods of classical order two satisfy (eq:pair)
    from pep_data import PUBLISHED_METHODS
    done = []
    for name in PUBLISHED_METHODS:
        m = published(name)
        if name.startswith("PEP") and m.p == 2:
            A, b = m.mp()
            W = Weights(A, b)
            c = W.mulA([mp.mpf(1)] * m.s)
            h = c[1]
            d = max([abs(x - y * (y - h) / (2 * (1 - h))) for x, y in zip(W.mulA(c), c)]
                    + [abs(x - y * (1 - h / 2 - z) / (1 - h)) for x, y, z in zip(W.mulAT(b), b, c)])
            done.append((name, mp.nstr(d, 2), d < 1e-11))
    check("published methods with p = 2 satisfy (eq:pair)", len(done) >= 4 and all(x[2] for x in done), "; ".join(f"{a} {b}" for a, b, _ in done))

    # six stages with a_65 = 1
    half = Fr(1, 2)
    A = [[Fr(0)] * 6 for _ in range(6)]
    A[1][0], A[3][2], A[4][0], A[5][4] = half, Fr(1), half, Fr(1)
    b = [Fr(0), Fr(0), half, half, Fr(0), Fr(0)]
    c = [sum(r) for r in A]
    d1 = all(sum(b[i] * A[i][j] for i in range(6)) == b[j] * (1 - c[j]) for j in range(6))
    check("six-stage example", c == [0, half, 0, 1, half, 1] and d1 and all(c[5 - i] == 1 - c[i] and b[5 - i] == b[i] for i in range(6))
          and sum(x * y for x, y in zip(b, c)) == half and b[1] == 0)


def limit_example():
    """The seven-stage example of the section on the limit c_2 -> 0, from the digits and formulas in the text."""
    part = SOURCE[SOURCE.index("As an example take $s=7$"):]
    part = part[:part.index(r"\end{gather*}")]
    c = {int(i): mp.mpf(x) for i, x in re.findall(r"c_(\d)=(-?[\d.]+)", part)}
    a = {(int(i), int(j)): mp.mpf(x) for i, j, x in re.findall(r"a_\{(\d)(\d)\}=(-?[\d.]+)", part)}
    s, c[7] = 7, mp.mpf(1)
    M, r = mp.matrix(5, 5), mp.matrix(5, 1)
    for k in range(3, 8):
        for i in range(3, 8):
            M[k - 3, i - 3] = c[i] ** (k - 1)
        r[k - 3] = mp.mpf(1) / k
    x = mp.lu_solve(M, r)
    b = {i: x[i - 3] for i in range(3, 8)}
    eps, b1 = mp.mpf(1) / 2 - mp.fsum(b[i] * c[i] for i in b), 1 - mp.fsum(b.values())
    dl = {i: c[i] ** 2 / 2 - mp.fsum(a[i, j] * c[j] for j in range(3, i)) for i in range(3, s)}
    a1 = {i: c[i] - mp.fsum(a[i, j] for j in range(3, i)) for i in range(3, s)}
    for j in range(3, s):
        a[s, j] = (b[j] * (1 - c[j]) - mp.fsum(b[i] * a[i, j] for i in range(j + 1, s))) / b[s]
    dl[s] = (eps - mp.fsum(b[i] * dl[i] for i in range(3, s))) / b[s]
    a1[s] = (b1 - 2 * eps - mp.fsum(b[i] * a1[i] for i in range(3, s))) / b[s]
    out = []
    for k in (2, 6):
        h = mp.mpf(10) ** -k
        A = [[mp.mpf(0)] * s for _ in range(s)]
        A[1][0] = h
        for i in range(3, s + 1):
            A[i - 1][0], A[i - 1][1] = a1[i] - dl[i] / h, dl[i] / h
            for j in range(3, i):
                A[i - 1][j - 1] = a[i, j]
        bb = [b1 - eps / h, eps / h] + [b[i] for i in range(3, s + 1)]
        res = residuals(Method("limit", 7, 4, 7, [[mp.nstr(y, 50) for y in row] for row in A], [mp.nstr(y, 50) for y in bb]))[0]
        out.append((res, value(f"limit:res:{k}")))
    check("limit example: residuals from the printed digits", all(abs(x / y - 1) < 0.02 for x, y in out),
          ", ".join(mp.nstr(x, 3) for x, _ in out))


def stability():
    ok = []
    for fam in FLAGSHIPS + ["PEP(11,6,8)"]:
        m = new_method(fam)
        beta = stability_polynomial(m) + [mp.mpf(0)] * 20
        k = -(-(m.q + 1) // 2)
        coef = [mp.fsum((-1) ** (l - i) * beta[i] * beta[2 * l - i] for i in range(2 * l + 1)) for l in range(1, k + 1)]
        e, d = leading_amplification(m)
        ok.append(all(abs(x) < 1e-30 for x in coef[:-1]) and e == 2 * k and abs(coef[-1] - d) < 1e-30
                  and (d > 0) == (float(VALUES["istab:" + fam]) == 0))
    check("stability: |R(iy)|^2 = 1 + d y^(2m), sign of d and I_stab", all(ok), f"{len(ok)} methods")


def typed_numbers():
    """Numbers and orderings that appear in the prose without \\val."""
    E = lambda tag, name, n: value(f"{tag}:e:{name}:{n}")
    classical = ["RK(4,4)", "Butcher97_sqrt21", "Vern7", "CooperVerner8b", "DOP853", "Vern8"]
    cols = (("ns", 6400), ("hh", 4800), ("bbm", 960))
    names = [k.split(":")[2] for k in VALUES if k.startswith("ns:e:") and k.endswith(":6400")]
    check("PEP(6,2,7) has the smallest energy error (three problems)",
          all(min(names, key=lambda x: E(t, x, n)) == "PEP(6,2,7)" for t, n in cols))
    f = [min(E(t, x, n) for x in classical) / E(t, "PEP(6,2,7)", n) for t, n in cols]
    check("factors 4 to 11 compared with the best classical method", 4 <= min(f) and max(f) <= 11, ", ".join(mp.nstr(x, 3) for x in f))
    f = [E(t, old, n) / E(t, new, n) for t, n in cols for new in ("PEP(8,4,7)", "PEP(10,4,8)") for old in ("PEP(6,3,6)", "PEP(7,4,6)")]
    check("factors 7 to 1500 compared with PEP(6,3,6), PEP(7,4,6)", 6.5 <= min(f) and max(f) <= 1500, f"{mp.nstr(min(f), 3)} .. {mp.nstr(max(f), 4)}")
    check("PEP(8,4,7) has larger energy errors than Verner 7(6)", all(E(t, "PEP(8,4,7)", n) > E(t, "Vern7", n) for t, n in cols))
    p4 = [x for x in names if re.match(r"PEP\(\d+,[4-7],[78]\)", x)]
    check("p >= 4: not better than the best classical method (up to 15 %)",
          all(E(t, x, n) > 0.85 * min(E(t, y, n) for y in classical) for t, n in cols for x in p4), f"{len(p4)} methods")
    bench = read_json("benchmarks/benchmark_results.json")["benchmarks"]["henon_heiles"]
    lost = {(n, k) for n, pts in bench.items() for k, p in enumerate(pts) if p["energy_err"] is None or not p["energy_err"] < 1e3}
    want = {"PEP(6,3,6)", "PEP(8,5,7)", "PEP(9,4,7)", "PEP(10,5,8)", "PEP(11,4,8)", "Butcher97_sqrt21", "CooperVerner8b"}
    extra = {n for n, _ in lost} - want
    check("Henon-Heiles: list of unbounded solutions", want <= {n for n, _ in lost} and {k for _, k in lost} == {0} and not extra, str(extra or len(lost)))
    lv = {k[3:]: value(k) for k in VALUES if k.startswith("lv:")}
    top = sorted(lv, key=lv.get)
    check("Lotka-Volterra: extremes", top[0] == "DOP853" and top[-1] == "PEP(8,2,8)" and set(top[-3:]) <= {"PEP(6,2,7)", "PEP(7,2,7)", "PEP(8,2,8)"})
    wave = {k[5:]: value(k) for k in VALUES if k.startswith("wave:") and k != "wave:rho" and "_bal" not in k}
    better = ["PEP(7,2,7)", "PEP(11,4,8)", "PEP(8,3,7)"]
    check("wave equation: ordering", max(wave, key=wave.get) == "RK(4,4)" and all(wave[x] > wave["DOP853"] > wave["Vern8"] for x in better)
          and sorted((x for x in wave if x != "RK(4,4)"), key=wave.get)[-3:] == better[::-1] and wave["PEP(10,5,8)"] < wave["Vern8"])
    long = lambda p, n: value(f"long:{p}:{n}")
    check("long time: PEP(6,2,7) smallest", all(min(classical[:1] + classical[2:3] + classical[4:] + ["PEP(6,2,7)", "PEP(8,4,7)", "PEP(10,4,8)", "PEP(11,4,8)"],
          key=lambda n: long(p, n)) == "PEP(6,2,7)" for p in ("nonsep_4d", "henon_heiles")))
    table = (PAPER / "tables/methods.tex").read_text(encoding="utf-8")
    res = [mp.mpf(m) * mp.mpf(10) ** int(e) for m, e in re.findall(r"\$([\d.]+)\\cdot 10\^\{(-\d+)\}\$ & -- \\\\", table)]
    check("residuals of the methods without proof lie in [1e-71, 1e-32]", len(res) == table.count("& -- \\\\") and min(res) > mp.mpf("1e-71") and max(res) < mp.mpf("1e-32"),
          f"{len(res)} methods, {mp.nstr(min(res), 2)} .. {mp.nstr(max(res), 2)}")
    coef = [float(VALUES["coef:" + f]) for f in catalog()]
    check("coefficients: maximum attained by PEP(11,4,8), most below 1.5", max(coef) == float(VALUES["coef:PEP(11,4,8)"]) and sum(x < 1.5 for x in coef) > 0.7 * len(coef),
          f"{sum(x < 1.5 for x in coef)} of {len(coef)} below 1.5")
    base = read_json("benchmarks/baselines.json")["methods"]
    check("classical methods: smallest maximal coefficient", abs(min(m["max_coeff"] for m in base.values()) - float(VALUES["baselines:coefmin"])) < 0.005)
    ist = {f: float(VALUES["istab:" + f]) for f in catalog()}
    top3 = sorted(ist, key=ist.get)[-3:]
    check("largest I_stab/s in the table of methods", set(top3) == set(better) and ist["PEP(10,5,8)"] < min(ist[f] for f in better) / 2, str(top3))
    raw = json.loads(next((ROOT / "results/raw/homotopy").glob("PEP_8_4_7_*f4ecbc598f.json")).read_text(encoding="utf-8"))
    dist = lean_distance(Method("alternative", 8, 4, 7, raw["A"], raw["b"]), lean_certificates()["PEP_8_4_7_maxstab"])
    check("alternative PEP(8,4,7) is the second certified one", dist < 1e-30 and f"{raw['I_stab_per_s']:.3f}" == VALUES["alt:istab:PEP(8,4,7)"], mp.nstr(dist, 2))
    o1 = {f: value("order+1:" + f) for f in catalog() if f.endswith(",7)")}
    check("defects for PEP order 8 (q = 7)", min(o1, key=o1.get) == "PEP(6,2,7)" and max(o1, key=o1.get) == "PEP(8,5,7)")
    lam = VALUES["net:C(2)+D(1):(10,4,8)"], VALUES["lin:C(2)+D(1):(7,3,7)"], VALUES["lin:C(2)+D(1)+b2:(7,3,7)"], VALUES["lin:C(2)+D(1)+b2:(10,4,8)"]
    check("simplifying assumptions: 21 of 40 equations removed", lam == ("+30", "19", "17", "37"), str(lam))
    # Henon-Heiles initial energy
    x, y = Fr(1, 10), Fr(-1, 2)
    check("Henon-Heiles: initial energy 1/6", (x * x + y * y) / 2 + x * x * y - y ** 3 / 3 == Fr(1, 6))


def lean():
    """Names of Lean theorems in the text exist in the library, and the library has no sorry or native_decide."""
    src = {p: p.read_text(encoding="utf-8") for p in (ROOT / "lean_proofs/PepRK").rglob("*.lean")}
    audit = src[ROOT / "lean_proofs/PepRK/Audit.lean"]
    names = {n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]*)\}|\\texttt\{(Certs[^}]*)\}", FULL) for n in n if n}
    names -= {"#1", "sorry", "native_decide"}
    declared = "\n".join(src.values())
    missing = []
    for n in sorted(names):
        last = n.split(".")[-1]
        if n.startswith("Certs."):
            ok = (ROOT / "lean_proofs/PepRK/Certs" / (n.split(".")[1] + ".lean")) in src and f"PepRK.{n}" in audit
        elif n == "Collapse.c2d1_p_q":  # family of theorems c2d1_4_7, c2d1_5_7, ...
            ok = all(re.search(rf"theorem c2d1_{p}_{q}\b", declared) for p in (4, 5, 6) for q in (7, 8))
        else:
            ok = re.search(rf"theorem\s+(?:[\w.]*\.)?{re.escape(last)}\b", declared) is not None
        if not ok:
            missing.append(n)
    check("Lean names exist in the library", not missing, f"{len(names)} names, missing: {missing}")
    imported = set(re.findall(r"import PepRK\.([\w.]+)", (ROOT / "lean_proofs/PepRK.lean").read_text(encoding="utf-8") + audit))
    bad = [p.name for p, t in src.items() if re.search(r"^\s*(?:sorry|admit)\b|by\s+native_decide", re.sub(r"--.*|/-.*?-/", "", t, flags=re.S), re.M)]
    check("no sorry or native_decide in the Lean sources", not bad, str(bad) if bad else f"{len(imported)} modules imported")
    row = re.search(r"\| `c2d1`[^\n]*", (ROOT / "lean_proofs/LEAN_REPORT.md").read_text(encoding="utf-8"))[0]
    nums = [int(x) for x in re.findall(r"\| (\d+) ", row)]
    check("numbers of equations in the Lean reduction", nums[2:] == [18, 19, 20, 38, 39, 40], str(nums))


def intervals():
    d = json.loads((PAPER / "data/intervals.json").read_text(encoding="utf-8"))
    fams = [k for k in d if k.startswith("PEP")] or list(d.get("methods", {}))
    check("interval proofs cover all methods with p = 2", set(fams) == {f for f in catalog() if f.split(",")[1] == "2"}, ", ".join(sorted(fams)))
    check("interval proofs: kappa < 1", all(value("iv:kappa:" + f) < 1 for f in fams), VALUES["iv:kappa:max"])


# ----------------------------------------------------------------------------------------------- 6. compilation

def engine():
    local = PAPER / ".tools" / "tectonic.exe"
    for name in ("latexmk", "pdflatex", "xelatex", "lualatex", "tectonic"):
        if shutil.which(name):
            return name, shutil.which(name)
    return ("tectonic", str(local)) if local.exists() else (None, None)


def compile_paper():
    name, exe = engine()
    if exe is None:
        print("      no TeX engine found; compilation skipped")
        return
    env = dict(os.environ)
    if name == "tectonic":
        tmp = PAPER / ".tools" / "tmp"
        tmp.mkdir(parents=True, exist_ok=True)
        env.update(TECTONIC_CACHE_DIR=str(PAPER / ".tools/cache"), TEMP=str(tmp), TMP=str(tmp))
        cmds = [[exe, "-X", "compile", "--keep-logs", TEX.name]]
    elif name == "latexmk":
        cmds = [[exe, "-pdf", "-interaction=nonstopmode", TEX.name]]
    else:
        run = [exe, "-interaction=nonstopmode", TEX.name]
        cmds = [run, ["bibtex", TEX.stem], run, run]
    code = 0
    for c in cmds:
        r = subprocess.run(c, cwd=PAPER, env=env, capture_output=True, text=True, encoding="utf-8", errors="replace", stdin=subprocess.DEVNULL)
        code = max(code, r.returncode)
    if code:
        print((r.stdout + r.stderr)[-3000:])
    check(f"compilation with {name}", code == 0)


def tex_log():
    log, pdf = TEX.with_suffix(".log"), TEX.with_suffix(".pdf")
    if not (log.exists() and pdf.exists()):
        print("      no log file; TeX checks skipped")
        return
    newest = max(p.stat().st_mtime for p in [TEX, PAPER / "references.bib", *TABLES.values()])
    check("PDF is newer than all sources", pdf.stat().st_mtime >= newest)
    t = re.sub(r"\n(?=\S{0,3}\S* on input line)", "", log.read_text(encoding="utf-8", errors="replace"))
    check("no undefined references or citations", not re.search(r"undefined|There were undefined|multiply defined", t))
    check("no missing characters", "Missing character" not in t)
    over = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide\)", t)]
    check("overfull lines below 6 pt", not over or max(over) < 6, str(over))
    pages = re.search(r"Output written on .*?\((\d+) pages", t)
    print(f"      {pdf.name}: {pdf.stat().st_size // 1024} kB" + (f", {pages[1]} pages" if pages else ""))


def main():
    mp.mp.dps = 60
    files()
    references()
    wording()
    tableaux()
    trees_and_counts()
    theorem_free_trees()
    theorem_relations()
    examples()
    limit_example()
    stability()
    typed_numbers()
    lean()
    intervals()
    check("referee/LOCK.sha256 is intact", oracle.verify_lock())
    if "--no-tex" not in sys.argv:
        compile_paper()
    tex_log()
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(failed)} of {len(RESULTS)} checks passed")
    for n in failed:
        print("  failed:", n)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""
Code generator: referee/tables_order8.json  ->  tables_gen.hpp   (read-only on the referee side)

Everything the C++ solver knows about trees / B-series / PEP conditions comes from here.
Two *independent* encodings of the PEP conditions are emitted:

  Form R ("referee")  : u -> v (modified equation recursion, `mod_eq_terms`) -> annihilator rows.
                        Reproduces arena/polisher.py row by row (same order, same normalisation).

  Form H ("hamilton") : derived here from the rooted trees by expanding H(y1) - H(y0) directly.
                        For every free (unrooted) tree tau with r+1 nodes that is not superfluous
                            E(tau) = sum_{v in tau} (-1)^dist(v,v0) * prod_{branches B at v} u(B) = 0
                        One condition per non-superfluous free tree -> 1,1,3,4,11,19,47 for r=2..8,
                        i.e. exactly the referee's PEP counts.  Products only involve u, so residual
                        and Jacobian are far cheaper than Form R.

  Form L ("linear")   : Form H with the already-imposed classical conditions (orders <= p)
                        substituted, u(t) = 1/gamma(t).  When 2(p+1) > q every PEP condition is then
                        *linear in u*, hence linear in b: this is what makes variable projection exact.

The tree DAG is emitted as constexpr tables:
  phi[t]  = phi[PHI_PREV[t]] * Aphi[PHI_CHILD[t]]           (Butcher product, 1 multiply per stage)
  L[m]    = b*phi[t]                (root-marked)  or  (A^T L[MK_SRC]) * phi[MK_SUB]
  du(t)/da_ij = sum_edges mult * L[E_MK][i] * phi[E_SUB][j]  (reverse mode over marked trees)
"""
from __future__ import annotations

import hashlib
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from math import factorial, gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARENA = HERE.parent.parent
TABLES = ARENA / "referee" / "tables_order8.json"
OUT = HERE / "tables_gen.hpp"

raw = TABLES.read_bytes()
T = json.loads(raw.decode("utf-8"))
trees = T["trees"]
NT = len(trees)
QMAX = T["max_order"]

# --------------------------------------------------------------------------- trees
canon = [None] * NT
idx_of = {}
for t in trees:
    c = tuple(sorted(canon[k] for k in t["children"]))
    canon[t["idx"]] = c
    idx_of[c] = t["idx"]
assert len(idx_of) == NT
order = [t["order"] for t in trees]
sigma = [t["sigma"] for t in trees]
gamma = [t["gamma"] for t in trees]
assert order == sorted(order), "tables must be sorted by order"
ORD_BEG = [0] * (QMAX + 2)
for r in range(1, QMAX + 2):
    ORD_BEG[r] = sum(1 for o in order if o < r)

# phi DAG: peel one child off the root (peel the child with the largest index -> shallow DAG)
phi_prev, phi_child = [0] * NT, [0] * NT
for t in range(NT):
    ch = sorted(trees[t]["children"])
    if not ch:
        phi_prev[t] = phi_child[t] = -1
        continue
    k = ch[-1]
    rest = tuple(sorted(canon[c] for c in ch[:-1]))
    phi_prev[t] = idx_of[rest]
    phi_child[t] = k


# --------------------------------------------------------------------------- explicit node lists
def explode(c):
    """canonical tuple -> parent[], children[] (node 0 = root)"""
    parent, children = [-1], [[]]

    def rec(node, nid):
        for sub in node:
            cid = len(parent)
            parent.append(nid)
            children.append([])
            children[nid].append(cid)
            rec(sub, cid)

    rec(c, 0)
    return parent, children


def enc(children, u, mark=-1, drop=-1):
    """(marked) canonical encoding of the subtree at u, ignoring node `drop` and its descendants"""
    kids = tuple(sorted(enc(children, w, mark, drop) for w in children[u] if w != drop))
    return (1 if u == mark else 0, kids)


def enc_plain(children, u, drop=-1):
    return tuple(sorted(enc_plain(children, w, drop) for w in children[u] if w != drop))


# marked trees of order <= QMAX-1
mk_index = {}
mk_info = []  # (order, root_tree or -1, src, sub)


def marked(children, parent, m, size, drop=-1):
    """index of the marked tree (tree minus `drop` branch, mark m); creates the recursion chain"""
    key = enc(children, 0, m, drop)
    if key in mk_index:
        return mk_index[key]
    if m == 0:
        rec = (size, idx_of[enc_plain(children, 0, drop)], -1, -1)
    else:
        # L(T,m) = (A^T L(T \ sub(m), parent(m))) * phi_sub(m)
        sub = enc_plain(children, m, drop)
        ch2 = [list(x) for x in children]
        if drop >= 0:
            for x in ch2:
                if drop in x:
                    x.remove(drop)
        src = marked(ch2, parent, parent[m], size - order[idx_of[sub]], drop=m)
        rec = (size, -1, src, idx_of[sub])
    mk_index[key] = len(mk_info)
    mk_info.append(rec)
    return mk_index[key]


edges = []  # per tree: list of (mk, sub, mult)
for t in range(NT):
    parent, children = explode(canon[t])
    cnt = Counter()
    for c in range(1, len(parent)):
        sub = idx_of[enc_plain(children, c)]
        mk = marked(children, parent, parent[c], order[t] - order[sub], drop=c)
        cnt[(mk, sub)] += 1
    edges.append(sorted((a, b, m) for (a, b), m in cnt.items()))

# make sure root-marked trees exist for all orders <= QMAX-1 and renumber by (order, creation)
perm = sorted(range(len(mk_info)), key=lambda k: (mk_info[k][0], k))
inv = {old: new for new, old in enumerate(perm)}
mk_info = [mk_info[k] for k in perm]
mk_info = [(o, rt, inv[s] if s >= 0 else -1, sb) for (o, rt, s, sb) in mk_info]
edges = [[(inv[a], b, m) for (a, b, m) in e] for e in edges]
for k, (o, rt, s, sb) in enumerate(mk_info):
    assert s < k
NMK = len(mk_info)
MK_BEG = [sum(1 for x in mk_info if x[0] < r) for r in range(0, QMAX + 1)]
MK_BEG.append(NMK)


# --------------------------------------------------------------------------- Form H: free trees
def free_tree_conditions(r):
    """all E(tau) for free trees with r+1 nodes, as {monomial(sorted branch idx): int coeff}, |Aut|"""
    out = {}
    for t in range(ORD_BEG[r], ORD_BEG[r + 1]):
        parent, children = explode((canon[t],))  # leaf-root + T
        n = r + 1
        adj = [[] for _ in range(n)]
        for c in range(1, n):
            adj[c].append(parent[c])
            adj[parent[c]].append(c)

        def rooted(u, p):
            return tuple(sorted(rooted(w, u) for w in adj[u] if w != p))

        dist = [0] * n
        stack = [(0, -1)]
        while stack:
            u, p = stack.pop()
            for w in adj[u]:
                if w != p:
                    dist[w] = dist[u] + 1
                    stack.append((w, u))
        roots = [rooted(v, -1) for v in range(n)]
        key = max(roots)
        if key in out:
            continue
        # superfluous iff some automorphism maps v to v' at odd distance
        by = defaultdict(set)
        for v in range(n):
            by[roots[v]].add(dist[v] % 2)
        if any(len(x) > 1 for x in by.values()):
            out[key] = None
            continue
        poly = Counter()
        for v in range(n):
            mon = tuple(sorted(idx_of[rooted(w, v)] for w in adj[v]))
            poly[mon] += (-1) ** dist[v]
        # |Aut(tau)| = sigma(tau_v) * |orbit(v)|, sigma of a rooted tree with n nodes from its branches
        v = 0
        mon = tuple(sorted(idx_of[rooted(w, v)] for w in adj[v]))
        sg = 1
        for k, mult in Counter(mon).items():
            sg *= factorial(mult) * sigma[k] ** mult
        aut = sg * sum(1 for w in range(n) if roots[w] == roots[v])
        # exact flow must satisfy it
        chk = Fraction(0)
        for mon, c in poly.items():
            z = Fraction(c)
            for k in mon:
                z /= gamma[k]
            chk += z
        assert chk == 0, "exact flow violates a free-tree condition?!"
        out[key] = ({m: c for m, c in poly.items() if c}, aut)
    return [v for v in out.values() if v is not None], sum(1 for v in out.values() if v is None)


H_rows = []  # (order, aut, [(coef, [trees...])...])
for r in range(2, QMAX + 1):
    conds, nsup = free_tree_conditions(r)
    want = T["ep_by_order"][str(r)]["num_pep_conditions"]
    assert len(conds) == want, (r, len(conds), want)
    for poly, aut in conds:
        H_rows.append((r, aut, sorted((c, list(m)) for m, c in poly.items())))
H_ORD_BEG = [sum(1 for h in H_rows if h[0] < r) for r in range(0, QMAX + 2)]

# --------------------------------------------------------------------------- structural zeros
def height(c):
    return 0 if not c else 1 + max(height(k) for k in c)


# phi[t][i] == 0 for i < HT[t]  (explicit method);  L[m][i] == 0 unless MK_LO[m] <= i <= s-1-MK_DEP[m]
HT = [height(c) for c in canon]
MK_LO, MK_DEP = [], []
for o_, rt_, src_, sub_ in mk_info:
    if rt_ >= 0:
        MK_LO.append(HT[rt_])
        MK_DEP.append(0)
    else:
        MK_LO.append(HT[sub_])
        MK_DEP.append(MK_DEP[src_] + 1)

# --------------------------------------------------------------------------- Form L
# rows  sum_t C[t] * (u(t) - 1/gamma(t)) = 0 , t of order > p only; exact when 2(p+1) > r
L_tab = {}
for p in range(2, QMAX):
    rmax = min(QMAX, 2 * p + 1)
    rows = []
    for r, aut, terms in H_rows:
        if r <= p or r > rmax:
            continue
        C = defaultdict(Fraction)
        for c, mon in terms:
            big = [k for k in mon if order[k] > p]
            assert len(big) <= 1
            if not big:
                continue
            w = Fraction(c)
            for k in mon:
                if k != big[0]:
                    w /= gamma[k]
            C[big[0]] += w
        C = {k: v for k, v in sorted(C.items()) if v != 0}
        assert C, "empty linear row"
        rows.append((r, C))
    L_tab[p] = (rmax, rows)

# --------------------------------------------------------------------------- Form R
R_rows = []
for r in range(1, QMAX + 1):
    for row in T["ep_by_order"][str(r)].get("annihilator_sparse", []) if r > 1 else []:
        sp = row["w_sparse"]
        R_rows.append((r, sum(c * c for _, c in sp), sp))
R_ORD_BEG = [sum(1 for h in R_rows if h[0] < r) for r in range(0, QMAX + 2)]


# --------------------------------------------------------------------------- emit
def arr(name, vals, ctype="int", per=24):
    vals = list(vals)
    if not vals:
        vals = [0]
    body = ",\n  ".join(", ".join(str(v) for v in vals[i : i + per]) for i in range(0, len(vals), per))
    return f"inline constexpr {ctype} {name}[{len(vals)}] = {{\n  {body}}};\n"


o = []
o.append("// AUTO-GENERATED by gen_tables.py from referee/tables_order8.json -- DO NOT EDIT\n")
o.append(f"// source sha256 = {hashlib.sha256(raw).hexdigest()}\n#pragma once\n#include <cstdint>\nnamespace tb {{\n")
o.append(f"inline constexpr int NT = {NT};\ninline constexpr int QMAX = {QMAX};\n")
o.append(arr("ORD_BEG", ORD_BEG))
o.append(arr("ORDER", order))
o.append(arr("SIGMA", sigma))
o.append(arr("GAMMA", gamma))
o.append(arr("PHI_PREV", phi_prev, "int16_t"))
o.append(arr("PHI_CHILD", phi_child, "int16_t"))
o.append(f"// marked trees (cotangents)\ninline constexpr int NMK = {NMK};\n")
o.append(arr("MK_BEG", MK_BEG))
o.append(arr("MK_ROOT", [m[1] for m in mk_info], "int16_t"))
o.append(arr("MK_SRC", [m[2] for m in mk_info], "int16_t"))
o.append(arr("MK_SUB", [m[3] for m in mk_info], "int16_t"))
o.append(arr("HT", HT, "int8_t"))
o.append(arr("MK_LO", MK_LO, "int8_t"))
o.append(arr("MK_DEP", MK_DEP, "int8_t"))
E_BEG = [0]
for e in edges:
    E_BEG.append(E_BEG[-1] + len(e))
flat = [x for e in edges for x in e]
o.append(f"inline constexpr int NE = {len(flat)};\n")
o.append(arr("E_BEG", E_BEG))
o.append(arr("E_MK", [x[0] for x in flat], "int16_t"))
o.append(arr("E_SUB", [x[1] for x in flat], "int16_t"))
o.append(arr("E_MULT", [x[2] for x in flat], "int8_t"))

o.append(f"// Form H rows (free-tree energy conditions), orders 2..{QMAX}\ninline constexpr int NH = {len(H_rows)};\n")
o.append(arr("H_ORD_BEG", H_ORD_BEG))
o.append(arr("H_AUT", [h[1] for h in H_rows]))
tbeg, coef, fbeg, fac = [0], [], [0], []
for _, _, terms in H_rows:
    for c, m in terms:
        coef.append(c)
        fac.extend(m)
        fbeg.append(len(fac))
    tbeg.append(len(coef))
o.append(arr("H_TBEG", tbeg))
o.append(arr("H_COEF", coef, "int8_t"))
o.append(arr("H_FBEG", fbeg))
o.append(arr("H_FAC", fac, "int16_t"))

o.append("// Form L: PEP rows linear in u (hence in b) once orders <= P are imposed; valid for order r <= RMAX\n")
o.append("template <int P> struct LT;\n")
for p, (rmax, rows) in L_tab.items():
    lb, lt, ln, ld = [0], [], [], []
    for r, C in rows:
        for k, v in C.items():
            lt.append(k)
            ln.append(v.numerator)
            ld.append(v.denominator)
        lb.append(len(lt))
    ob = [sum(1 for x in rows if x[0] < r) for r in range(0, QMAX + 2)]
    o.append(f"template <> struct LT<{p}> {{\n static constexpr int RMAX = {rmax}, NROW = {len(rows)}, NNZ = {len(lt)};\n")
    for nm, vals, ct in (("ORD_BEG", ob, "int"), ("BEG", lb, "int"), ("TREE", lt, "int16_t"), ("NUM", ln, "int32_t"), ("DEN", ld, "int32_t")):
        o.append(" " + arr(nm, vals, ct).replace("inline constexpr", "static constexpr"))
    o.append("};\n")

o.append("// Form R: modified-equation recursion v = u - sum c * prod v^pw, then annihilator rows on v/sigma\n")
mbeg, mnum, mden, mfb, mft, mfp = [0], [], [], [0], [], []
for t in range(NT):
    for term in T["mod_eq_terms"][t]:
        mnum.append(term["num"])
        mden.append(term["den"])
        for ti, pw in term["factors"]:
            mft.append(ti)
            mfp.append(pw)
        mfb.append(len(mft))
    mbeg.append(len(mnum))
o.append(f"inline constexpr int NMOD = {len(mnum)};\n")
o.append(arr("M_BEG", mbeg))
o.append(arr("M_NUM", mnum, "int32_t"))
o.append(arr("M_DEN", mden, "int32_t"))
o.append(arr("M_FBEG", mfb, "int32_t"))
o.append(arr("M_FT", mft, "int16_t"))
o.append(arr("M_FP", mfp, "int8_t"))
rbeg, rt, rc = [0], [], []
for _, _, sp in R_rows:
    for ti, c in sp:
        rt.append(ti)
        rc.append(c)
    rbeg.append(len(rt))
o.append(f"inline constexpr int NR = {len(R_rows)};\n")
o.append(arr("R_ORD_BEG", R_ORD_BEG))
o.append(arr("R_BEG", rbeg))
o.append(arr("R_NORM2", [h[1] for h in R_rows]))
o.append(arr("R_TREE", rt, "int16_t"))
o.append(arr("R_COEF", rc, "int32_t"))
o.append("}  // namespace tb\n")
OUT.write_text("".join(o), encoding="utf-8", newline="\n")

print(f"wrote {OUT} ({OUT.stat().st_size/1024:.0f} kB)")
print("trees per order      :", [ORD_BEG[r + 1] - ORD_BEG[r] for r in range(1, QMAX + 1)])
print("marked trees cum     :", MK_BEG)
print("edges                :", len(flat), "| edges for q<=7:", E_BEG[ORD_BEG[8]])
print("Form H rows by order :", [H_ORD_BEG[r + 1] - H_ORD_BEG[r] for r in range(2, QMAX + 1)], "terms", len(coef), "factors", len(fac))
for p, (rmax, rows) in L_tab.items():
    used = {k for _, C in rows for k in C}
    print(f"Form L p={p}: r<={rmax} rows {len(rows)} nnz {sum(len(C) for _, C in rows)} trees used {len(used)}")
print("Form R rows by order :", [R_ORD_BEG[r + 1] - R_ORD_BEG[r] for r in range(2, QMAX + 1)], "mod-eq monomials", len(mnum))

"""
Compact equation tables for the fast compiled engine.

The PEP conditions are used in their free-tree ("energy") form.  Expanding the
energy H(y1) - H(y0) of a B-series method along a canonical Hamiltonian field gives
one scalar condition per NON-SUPERFLUOUS free tree theta with r+1 vertices, r <= q:

    E(theta) = sum_{v in V(theta)} (-1)^{dist(v, v0)} * prod_{w ~ v} u(theta_{v->w}) = 0,

where theta_{v->w} is the branch at v through w rooted at w and u(.) are the
elementary weights b^T phi(.).  The number of conditions per order,
1,1,1,3,4,11,19,47, equals the referee's annihilator count, and both systems have
the same zero set (checked numerically in selftest()).  The energy form needs a few
hundred monomials instead of the 5721 terms of the modified-equation recursion.

Weights of order <= p are replaced by their exact values 1/gamma (the classical
equations are imposed separately), so for q <= 2p+1 every E(theta) is LINEAR in u.
"""

from __future__ import annotations

import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from referee.bseries_exact import tree_density, tree_to_butcher_str  # noqa: E402
from referee.oracle import TABLES  # noqa: E402

Tree = tuple


def _trees_as_tuples() -> List[Tree]:
    out: List[Tree] = []
    for rec in TABLES["trees"]:
        kids = []
        for ci, pw in rec["child_mults"]:
            kids += [out[ci]] * pw
        out.append(tuple(sorted(kids)))
    return out


TREES: List[Tree] = _trees_as_tuples()
TINDEX: Dict[Tree, int] = {t: i for i, t in enumerate(TREES)}
ORDER = [rec["order"] for rec in TABLES["trees"]]
GAMMA = [rec["gamma"] for rec in TABLES["trees"]]


def _adjacency(t: Tree) -> Dict[int, List[int]]:
    adj: Dict[int, List[int]] = {0: []}

    def build(node: Tree, nid: int) -> None:
        for ch in node:
            cid = len(adj)
            adj[cid] = [nid]
            adj[nid].append(cid)
            build(ch, cid)

    build(t, 0)
    return adj


def _rooted(adj, root: int, parent: int = -1) -> Tree:
    return tuple(sorted(_rooted(adj, w, root) for w in adj[root] if w != parent))


@lru_cache(maxsize=None)
def energy_conditions(r: int) -> Tuple[Tuple[Tree, Tuple[Tuple[Tuple[Tuple[int, int], ...], int], ...]], ...]:
    """All E(theta) for free trees with r+1 vertices.

    Returns ((canonical rooted form, ((monomial, integer coeff), ...)), ...), where a
    monomial is a sorted tuple of (tree index, power)."""
    seen: Dict[Tree, tuple] = {}
    for t in TREES:
        if 1 + sum(_order(c) for c in t) != r:
            continue
        theta = tuple(sorted(t + ((),)))  # attach one more leaf at the root
        adj = _adjacency(theta)
        canon = min(_rooted(adj, v) for v in adj)
        if canon in seen:
            continue
        dist = {0: 0}
        stack = [0]
        while stack:
            v = stack.pop()
            for w in adj[v]:
                if w not in dist:
                    dist[w] = dist[v] + 1
                    stack.append(w)
        poly: Dict[tuple, int] = defaultdict(int)
        for v in adj:
            mon = Counter(TINDEX[_rooted(adj, w, v)] for w in adj[v])
            poly[tuple(sorted(mon.items()))] += (-1) ** dist[v]
        poly = {m: c for m, c in poly.items() if c != 0}
        seen[canon] = tuple(sorted(poly.items()))
    return tuple((k, v) for k, v in sorted(seen.items()) if v)


def _order(t: Tree) -> int:
    return 1 + sum(_order(c) for c in t)


class EquationTables:
    """Flat arrays describing F(x)=0 for PEP(s,p,q); s-independent."""

    def __init__(self, p: int, q: int):
        self.p, self.q = p, q
        nt = sum(1 for o in ORDER if o <= q)
        self.nt = nt
        self.order = np.array(ORDER[:nt], dtype=np.int32)

        # phi[t] = phi[rest[t]] * Aphi[child[t]]
        rest = np.zeros(nt, dtype=np.int32)
        child = np.zeros(nt, dtype=np.int32)
        for i in range(1, nt):
            t = TREES[i]
            c = max(t, key=lambda z: (_order(z), z))
            lst = list(t)
            lst.remove(c)
            rest[i] = TINDEX[tuple(sorted(lst))]
            child[i] = TINDEX[c]
        self.rest, self.child = rest, child

        # contexts: mu[c] = lam[parent] * phi[ctree], lam[-1] = b, lam[c] = A^T mu[c]
        ctx_id: Dict[Tuple[int, int], int] = {}
        ctx_list: List[Tuple[int, int]] = []

        def ctx(parent: int, forest: Tree) -> int:
            key = (parent, TINDEX[forest])
            if key not in ctx_id:
                ctx_id[key] = len(ctx_list)
                ctx_list.append(key)
            return ctx_id[key]

        pair_off = [0]
        pctx: List[int] = []
        psig: List[int] = []
        pmul: List[float] = []

        def visit(parent_ctx: int, t: Tree, mult: int) -> None:
            for c, m in Counter(t).items():
                lst = list(t)
                lst.remove(c)
                k = ctx(parent_ctx, tuple(sorted(lst)))
                pctx.append(k)
                psig.append(TINDEX[c])
                pmul.append(float(mult * m))
                if c != ():
                    visit(k, c, mult * m)

        for i in range(nt):
            visit(-1, TREES[i], 1)
            pair_off.append(len(pctx))
        # contexts are created parent-first inside visit()
        self.nc = len(ctx_list)
        self.cpar = np.array([a for a, _ in ctx_list], dtype=np.int32)
        self.ctree = np.array([b for _, b in ctx_list], dtype=np.int32)
        need = np.zeros(self.nc, dtype=np.int32)
        for a, _ in ctx_list:
            if a >= 0:
                need[a] = 1
        self.cneed = need
        self.pair_off = np.array(pair_off, dtype=np.int32)
        self.pctx = np.array(pctx, dtype=np.int32)
        self.psig = np.array(psig, dtype=np.int32)
        self.pmul = np.array(pmul, dtype=np.float64)

        # equations
        eqs = []  # (label, order, const, [(coef, [tree,...]), ...])
        for i in range(nt):
            if ORDER[i] <= p:
                eqs.append((f"CL({tree_to_butcher_str(TREES[i])})", ORDER[i],
                            Fraction(-1, GAMMA[i]), [(Fraction(1), [i])]))
        for r in range(p + 1, q + 1):
            for canon, poly in energy_conditions(r):
                const = Fraction(0)
                terms: Dict[tuple, Fraction] = defaultdict(Fraction)
                for mon, cf in poly:
                    c = Fraction(cf)
                    keep = []
                    for ti, pw in mon:
                        if ORDER[ti] <= p:
                            c *= Fraction(1, GAMMA[ti]) ** pw
                        else:
                            keep += [ti] * pw
                    if keep:
                        terms[tuple(keep)] += c
                    else:
                        const += c
                eqs.append((f"E({tree_to_butcher_str(canon)})", r, const,
                            [(c, list(m)) for m, c in terms.items() if c != 0]))
        self.labels = [e[0] for e in eqs]
        self.eq_order = np.array([e[1] for e in eqs], dtype=np.int32)
        self.m = len(eqs)
        eq_off, coef, foff, fidx, consts = [0], [], [0], [], []
        for lab, r, const, terms in eqs:
            nrm = float(sum(float(c) ** 2 for c, m in terms if max(ORDER[t] for t in m) == r)) ** 0.5
            nrm = nrm if nrm > 0 else 1.0
            consts.append(float(const) / nrm)
            for c, m in terms:
                coef.append(float(c) / nrm)
                fidx += m
                foff.append(len(fidx))
            eq_off.append(len(coef))
        self.eq_const = np.array(consts, dtype=np.float64)
        self.eq_off = np.array(eq_off, dtype=np.int32)
        self.tcoef = np.array(coef, dtype=np.float64)
        self.foff = np.array(foff, dtype=np.int32)
        self.fidx = np.array(fidx, dtype=np.int32)
        # exact data for the quad-precision path: numerators/denominators of c^2 norm
        self.exact_eqs = eqs


def reference_residual(x: np.ndarray, s: int, tab: EquationTables) -> np.ndarray:
    """Straightforward numpy evaluation (for testing the engine)."""
    A = np.zeros((s, s))
    k = 0
    for i in range(1, s):
        A[i, :i] = x[k : k + i]
        k += i
    b = x[k : k + s]
    phi = np.ones((tab.nt, s))
    aphi = np.zeros((tab.nt, s))
    aphi[0] = A @ phi[0]
    for t in range(1, tab.nt):
        phi[t] = phi[tab.rest[t]] * aphi[tab.child[t]]
        aphi[t] = A @ phi[t]
    u = phi @ b
    F = tab.eq_const.copy()
    for e in range(tab.m):
        for tt in range(tab.eq_off[e], tab.eq_off[e + 1]):
            F[e] += tab.tcoef[tt] * np.prod(u[tab.fidx[tab.foff[tt] : tab.foff[tt + 1]]])
    return F


def selftest() -> None:
    from arena.polisher import eval_residual_and_jacobian_f64, pack_tableau
    from referee.published_methods import PUBLISHED_METHODS

    print("free-tree energy conditions per order:",
          [len(energy_conditions(r)) for r in range(1, 9)], "(order 1 adds sum(b)=1)")
    for name in ["PEP(4,2,5)", "PEP(5,2,6)", "PEP(6,3,6)", "PEP(7,4,6)", "PEP(7,5,6)"]:
        m = PUBLISHED_METHODS[name]
        x = np.array([float(Fraction(str(v))) for v in pack_tableau(m["A"], m["b"])])
        s, p, q = m["s"], m["p"], m["q"]
        F = reference_residual(x, s, EquationTables(p, q))
        F1 = reference_residual(x, s, EquationTables(p, q + 1))
        r, _ = eval_residual_and_jacobian_f64(x, s, p, q)
        print(f"  {name}: |E|={np.abs(F).max():.1e} |referee|={np.abs(r).max():.1e}; at q+1: {np.abs(F1).max():.1e}")
    for p, q in [(2, 7), (3, 7), (4, 7), (4, 8), (5, 8)]:
        t = EquationTables(p, q)
        print(f"  tables p={p} q={q}: eqs={t.m} trees={t.nt} contexts={t.nc} pairs={len(t.pctx)} terms={len(t.tcoef)} "
              f"max factors={int(np.diff(t.foff).max())}")


if __name__ == "__main__":
    selftest()

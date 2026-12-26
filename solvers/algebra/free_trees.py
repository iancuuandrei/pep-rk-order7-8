"""
Free-tree formulation of the PEP conditions (Island Opus-Algebra).

THEOREM 1 (free-tree form).  Let u(tau) = b^T phi(tau) be the elementary weights of a
Runge-Kutta method and T a free (unrooted) tree with n = r+1 vertices.  Put

    E(T) = sum_{v in V(T)} (-1)^{d(v,v0)}  prod_{w ~ v} u( T_{v->w} ),

where T_{v->w} is the component of T - v containing the neighbour w, rooted at w.
Then the method is pseudo-energy-preserving of order q iff b^T 1 = 1 and E(T) = 0 for every
free tree with 3 <= |T| <= q+1 vertices.  E(T) vanishes identically when T is
"superfluous" (has an automorphism exchanging the two colour classes), so there is exactly
one equation per non-superfluous free tree: 1,1,3,4,11,19,47 for r = 2..8.

Everything here is exact (Fraction / integer) and independent of the referee's annihilator
matrices; `verify_equivalence` proves the two systems equal order by order.
"""

from __future__ import annotations

import sys
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from referee.bseries_exact import (  # noqa: E402
    generate_rooted_trees,
    tree_density,
    tree_order,
    tree_symmetry,
    tree_to_butcher_str,
    tree_to_level_sequence,
)

Tree = Tuple["Tree", ...]


# ---------------------------------------------------------------- rooted trees
@lru_cache(None)
def rooted(max_order: int = 8) -> Tuple[Tuple[Tree, ...], Dict[Tree, int]]:
    """All rooted trees up to max_order in the referee's index order."""
    by = generate_rooted_trees(max_order)
    lst: List[Tree] = []
    for r in range(1, max_order + 1):
        lst.extend(sorted(by[r], key=tree_to_level_sequence, reverse=True))
    return tuple(lst), {t: i for i, t in enumerate(lst)}


def bstr(t: Tree) -> str:
    return tree_to_butcher_str(t)


# ------------------------------------------------------------------ free trees
def _adj(t: Tree) -> List[List[int]]:
    adj: List[List[int]] = [[]]

    def rec(node: Tree, me: int) -> None:
        for c in node:
            k = len(adj)
            adj.append([me])
            adj[me].append(k)
            rec(c, k)

    rec(t, 0)
    return adj


def _root_at(adj, v: int, p: int = -1) -> Tree:
    return tuple(sorted(_root_at(adj, w, v) for w in adj[v] if w != p))


def free_canon(t: Tree) -> Tree:
    """Canonical representative of the free tree underlying the rooted tree t."""
    adj = _adj(t)
    return min(_root_at(adj, v) for v in range(len(adj)))


def is_superfluous(T: Tree) -> bool:
    """True iff some automorphism of the free tree swaps the two colour classes."""
    adj = _adj(T)
    col = [-1] * len(adj)
    col[0] = 0
    stack = [0]
    while stack:
        v = stack.pop()
        for w in adj[v]:
            if col[w] < 0:
                col[w] = 1 - col[v]
                stack.append(w)
    forms = defaultdict(set)
    for v in range(len(adj)):
        forms[_root_at(adj, v)].add(col[v])
    return any(len(s) == 2 for s in forms.values())


@lru_cache(None)
def free_trees(n: int) -> Tuple[Tree, ...]:
    """Free trees with n vertices (canonical rooted representative)."""
    by = generate_rooted_trees(n)
    return tuple(sorted({free_canon(t) for t in by[n]}))


def E_poly(T: Tree) -> Dict[Tuple[int, ...], Fraction]:
    """E(T) as polynomial in the elementary weights: {sorted tuple of tree idx: coeff}."""
    n = tree_order(T)
    trees, idx = rooted(max(8, n - 1))
    adj = _adj(T)
    col = [None] * n
    col[0] = 1
    st = [0]
    while st:
        v = st.pop()
        for w in adj[v]:
            if col[w] is None:
                col[w] = -col[v]
                st.append(w)
    out: Dict[Tuple[int, ...], Fraction] = defaultdict(Fraction)
    for v in range(n):
        mon = tuple(sorted(idx[_root_at(adj, w, v)] for w in adj[v]))
        out[mon] += col[v]
    return {m: c for m, c in out.items() if c != 0}


def pep_free_trees(q: int, r_min: int = 2) -> List[Tree]:
    """Non-superfluous free trees with r+1 vertices, r = r_min..q."""
    res = []
    for r in range(r_min, q + 1):
        res.extend(T for T in free_trees(r + 1) if not is_superfluous(T))
    return res


def free_str(T: Tree) -> str:
    """Readable form: root the free tree at a centroid-like vertex of max degree."""
    adj = _adj(T)
    n = len(adj)

    def heavy(v):
        def size(x, p):
            return 1 + sum(size(y, x) for y in adj[x] if y != p)

        return max((size(w, v) for w in adj[v]), default=0)

    v = min(range(n), key=lambda x: (heavy(x), -len(adj[x])))
    return bstr(_root_at(adj, v))


# ------------------------------------------------- exact equivalence with referee
def verify_equivalence(max_order: int = 8, seed: int = 1, verbose: bool = True) -> bool:
    """
    Exact proof (in Q) that {E(T)=0} and the referee's annihilator system coincide.

    At order r take v arbitrary-rational in the EP subspace for orders < r (so all lower PEP
    conditions hold) and symbolic at order r.  Both E(T) and the annihilators are then affine
    in the order-r unknowns; we check that the linear parts have equal row space and that
    E(T) vanishes whenever the annihilators do.
    """
    import random

    from referee.bseries_exact import _nullspace_basis_fraction, _rref_fraction
    from referee.oracle import TABLES

    rnd = random.Random(seed)
    trees, idx = rooted(8)
    rec = TABLES["trees"]
    for i, t in enumerate(trees):
        assert rec[i]["butcher"] == bstr(t), "index order mismatch with referee"
    N = len(trees)
    v = [Fraction(0)] * N
    u = [Fraction(0)] * N

    def u_of(i):
        s = v[i]
        for term in TABLES["mod_eq_terms"][i]:
            p = Fraction(term["num"], term["den"])
            for ti, pw in term["factors"]:
                p *= v[ti] ** pw
            s += p
        return s

    v[0] = u[0] = Fraction(1)
    ok = True
    for r in range(2, max_order + 1):
        idxs = TABLES["order_slices"][str(r)]
        loc = {ti: k for k, ti in enumerate(idxs)}
        ann = []
        for row in TABLES["ep_by_order"][str(r)]["annihilator_sparse"]:
            vec = [Fraction(0)] * len(idxs)
            for ti, c in row["w_sparse"]:
                vec[loc[ti]] = Fraction(c, rec[ti]["sigma"])
            ann.append(vec)
        # E(T) linear part in order-r u's (=v's at order r up to lower-order constants)
        Ts = [T for T in free_trees(r + 1) if not is_superfluous(T)]
        lin = []
        polys = []
        for T in Ts:
            P = E_poly(T)
            vec = [Fraction(0)] * len(idxs)
            for mon, c in P.items():
                if len(mon) == 1 and mon[0] in loc:
                    vec[loc[mon[0]]] += c
            lin.append(vec)
            polys.append(P)
        Ra, _ = _rref_fraction(ann)
        Re, _ = _rref_fraction(lin)
        same = Ra == Re and len(Ts) == len(ann)
        # choose v at order r at random INSIDE the EP subspace, and check E(T)=0 exactly
        basis = _nullspace_basis_fraction(ann, len(idxs))
        w = [Fraction(0)] * len(idxs)
        for bvec in basis:
            c = Fraction(rnd.randint(-9, 9), rnd.randint(1, 7))
            w = [a + c * x for a, x in zip(w, bvec)]
        for k, ti in enumerate(idxs):
            v[ti] = w[k]
        for ti in idxs:
            u[ti] = u_of(ti)

        def ev(P):
            s = Fraction(0)
            for mon, c in P.items():
                p = Fraction(c)
                for m in mon:
                    p *= u[m]
                s += p
            return s

        zero = all(ev(P) == 0 for P in polys)
        zero_sf = all(ev(E_poly(T)) == 0 for T in free_trees(r + 1) if is_superfluous(T))
        ok &= same and zero and zero_sf
        if verbose:
            print(
                f"order {r}: free trees |V|={r+1}: {len(free_trees(r+1)):3d}, superfluous "
                f"{len(free_trees(r+1))-len(Ts):2d}, E(T) eqs {len(Ts):2d} = referee {len(ann):2d}; "
                f"same row space: {same}; E(T)=0 on random EP field: {zero}; superfluous vanish: {zero_sf}"
            )
    return ok


def verify_quadrature_theorem(q: int = 8) -> bool:
    """Star K_{1,k}: E = u(t)^k - k*u([t^{k-1}])  =>  b^T c^{k-1} = 1/k for k=1..q."""
    trees, idx = rooted(8)
    ok = True
    for k in range(2, q + 1):
        star = free_canon(tuple(() for _ in range(k)))
        P = E_poly(star)
        bushy = idx[tuple(() for _ in range(k - 1))]
        want = {tuple([0] * k): Fraction(1), (bushy,): Fraction(-k)}
        sgn = P[tuple([0] * k)] if tuple([0] * k) in P else None
        P = {m: c * (1 if sgn == 1 else -1) for m, c in P.items()}
        ok &= P == want
        print(f"  K_1,{k}: E = u(t)^{k} - {k}*u({bstr(trees[bushy])})  exact match: {P == want}")
    return ok


if __name__ == "__main__":
    print("Equivalence of free-tree system with referee annihilators:", verify_equivalence())
    print("Quadrature theorem:", verify_quadrature_theorem())

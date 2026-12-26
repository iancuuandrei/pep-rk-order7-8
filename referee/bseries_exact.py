"""
Exact rational B-series, rooted trees, modified-equation substitution DAG,
and Celledoni-McLachlan-Owren-Quispel (2010) energy-preserving annihilators
up to order 8 (200 rooted trees).

All algebraic derivations are performed in exact rational arithmetic (Fraction)
from first principles with zero hand-typed high-order equations.
"""

from __future__ import annotations

import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Tuple

Tree = Tuple["Tree", ...]  # Canonical rooted tree: sorted tuple of child subtrees


def generate_rooted_trees(max_order: int = 8) -> Dict[int, List[Tree]]:
    """Generate all non-empty canonical rooted trees up to max_order."""
    trees: Dict[int, List[Tree]] = {1: [()]}
    for n in range(2, max_order + 1):
        res = set()

        def helper(rem: int, min_sz: int, cur: List[Tree]) -> None:
            if rem == 0:
                res.add(tuple(sorted(cur)))
                return
            for sz in range(min_sz, rem + 1):
                for t in trees[sz]:
                    helper(rem - sz, sz, cur + [t])

        helper(n - 1, 1, [])
        trees[n] = sorted(res)
    return trees


def tree_order(t: Tree) -> int:
    return 1 + sum(tree_order(c) for c in t)


def tree_symmetry(t: Tree) -> int:
    """Symmetry factor sigma(tau)."""
    counts = Counter(t)
    prod = 1
    for sub, mult in counts.items():
        prod *= math.factorial(mult) * (tree_symmetry(sub) ** mult)
    return prod


def tree_density(t: Tree) -> int:
    """Density gamma(tau)."""
    prod = tree_order(t)
    for c in t:
        prod *= tree_density(c)
    return prod


def tree_to_level_sequence(t: Tree, level: int = 1) -> List[int]:
    """Canonical RootedTrees.jl level sequence (children sorted descending)."""
    seq = [level]
    child_seqs = sorted([tree_to_level_sequence(c, level + 1) for c in t], reverse=True)
    for cs in child_seqs:
        seq.extend(cs)
    return seq


def tree_to_butcher_str(t: Tree) -> str:
    """Butcher bracket representation (e.g. 't', '[t]', '[t,t]', '[[t]]')."""
    if not t:
        return "t"
    return "[" + ",".join(tree_to_butcher_str(c) for c in t) + "]"


def _to_directed_tree(t: Tree) -> Tuple[int, List[Tuple[int, int]]]:
    """Convert canonical tree into node count and directed edges (parent, child) rooted at 0."""
    edges: List[Tuple[int, int]] = []

    def dfs(node: Tree, nid: int, nxt: int) -> int:
        for c in node:
            cid = nxt
            nxt += 1
            edges.append((nid, cid))
            nxt = dfs(c, cid, nxt)
        return nxt

    n = dfs(t, 0, 1)
    return n, edges


def _from_directed_children(children: Dict[int, List[int]], root: int) -> Tree:
    return tuple(sorted(_from_directed_children(children, c) for c in children[root]))


def tree_partitions(t: Tree) -> List[Tuple[Tree, Tuple[Tree, ...]]]:
    """
    Exact PartitionIterator matching RootedTrees.jl / Chartier-Hairer-Vilmart (2010).

    For a rooted tree t with n-1 edges, every subset S of edges to CUT yields:
      - forest: connected components after deleting S (each rooted at its shallowest node)
      - skeleton: rooted tree obtained by contracting each component to a single vertex.
    Returns list of (skeleton, tuple_of_forest_trees) over all 2^(n-1) edge subsets.
    """
    n, edges = _to_directed_tree(t)
    m = len(edges)
    out: List[Tuple[Tree, Tuple[Tree, ...]]] = []

    # Precompute parent pointers
    parent = [-1] * n
    for p, c in edges:
        parent[c] = p

    for mask in range(1 << m):
        # bit k == 1 means edge k is CUT
        cut_child = [False] * n
        for k, (p, c) in enumerate(edges):
            if (mask >> k) & 1:
                cut_child[c] = True

        # Find component root of each node (shallowest node in its component)
        comp_root = [0] * n
        for u in range(1, n):
            if cut_child[u]:
                comp_root[u] = u
            else:
                comp_root[u] = comp_root[parent[u]]

        # Build child maps within each component and between component roots (skeleton)
        comp_children: Dict[int, List[int]] = defaultdict(list)
        skel_children: Dict[int, List[int]] = defaultdict(list)
        comp_roots = [0]
        for u in range(1, n):
            if cut_child[u]:
                comp_roots.append(u)
                skel_children[comp_root[parent[u]]].append(u)
            else:
                comp_children[parent[u]].append(u)

        skeleton = _from_directed_children(skel_children, 0)
        forest = tuple(sorted(_from_directed_children(comp_children, r) for r in comp_roots))
        out.append((skeleton, forest))

    return out


def _to_undirected_adj(t: Tree) -> Dict[int, List[int]]:
    adj: Dict[int, List[int]] = {0: []}

    def build(node: Tree, nid: int, nxt: int) -> int:
        for c in node:
            cid = nxt
            nxt += 1
            adj[nid].append(cid)
            adj[cid] = [nid]
            nxt = build(c, cid, nxt)
        return nxt

    build(t, 0, 1)
    return adj


def _from_undirected_adj(adj: Dict[int, List[int]], root: int, parent: int = -1) -> Tree:
    return tuple(sorted(_from_undirected_adj(adj, v, root) for v in adj[root] if v != parent))


def ep_conjugates(t: Tree) -> List[Tuple[Tree, int]]:
    """
    Energy-preserving conjugates tau*(l) and root-to-leaf distance m(l)
    per Celledoni, McLachlan, Owren, Quispel (2010), Theorems 2-3.
    """
    if t == ():
        return [((), 0)]
    adj = _to_undirected_adj(t)
    res: List[Tuple[Tree, int]] = []

    def dfs(u: int, p: int, dist: int) -> None:
        if u != 0 and len(adj[u]) == 1:
            adj2 = {k: list(v) for k, v in adj.items()}
            adj2[p].remove(u)
            adj2[u].remove(p)
            adj2[0].append(u)
            adj2[u].append(0)
            t_star = _from_undirected_adj(adj2, p)
            res.append((t_star, dist))
        for v in adj[u]:
            if v != p:
                dfs(v, u, dist + 1)

    dfs(0, -1, 0)
    return res


def _rref_fraction(rows: List[List[Fraction]]) -> Tuple[List[List[Fraction]], List[int]]:
    """Exact RREF over Q. Returns (rref_matrix, pivot_cols)."""
    if not rows:
        return [], []
    M = [list(r) for r in rows]
    m, n = len(M), len(M[0])
    pivots: List[int] = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(n)]
        pivots.append(c)
        r += 1
    return M[:r], pivots


def _nullspace_basis_fraction(rows: List[List[Fraction]], n_cols: int) -> List[List[Fraction]]:
    """
    Compute exact basis of {x in Q^n_cols : M x = 0}.
    Equivalently, if rows span a subspace W <= Q^n_cols, returns exact basis of W^perp!
    """
    if not rows:
        # Entire space is nullspace
        return [[Fraction(1 if i == j else 0) for j in range(n_cols)] for i in range(n_cols)]
    R, pivots = _rref_fraction(rows)
    piv_set = set(pivots)
    free_cols = [c for c in range(n_cols) if c not in piv_set]
    basis: List[List[Fraction]] = []
    for fc in free_cols:
        vec = [Fraction(0)] * n_cols
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(pivots):
            vec[pc] = -R[row_idx][fc]
        basis.append(vec)
    return basis


def _clear_denominators_int(vec: List[Fraction]) -> List[int]:
    """Scale rational vector to primitive integer vector with positive first nonzero entry."""
    lcm_d = 1
    for x in vec:
        lcm_d = math.lcm(lcm_d, x.denominator)
    ints = [int(x * lcm_d) for x in vec]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    for v in ints:
        if v != 0:
            if v < 0:
                ints = [-z for z in ints]
            break
    return ints


def build_exact_tables(max_order: int = 8) -> dict:
    """
    Build the complete exact rational B-series + PEP table up to max_order.
    """
    trees_by_order = generate_rooted_trees(max_order)
    all_trees: List[Tree] = []
    for r in range(1, max_order + 1):
        # Order within each order r by descending level sequence (RootedTrees.jl style)
        ordered = sorted(trees_by_order[r], key=lambda t: tree_to_level_sequence(t), reverse=True)
        trees_by_order[r] = ordered
        all_trees.extend(ordered)

    tree_to_idx: Dict[Tree, int] = {t: i for i, t in enumerate(all_trees)}

    # Tree metadata
    tree_records = []
    for idx, t in enumerate(all_trees):
        child_indices = [tree_to_idx[c] for c in t]
        # Group identical children for fast exponentiation in DAG
        child_mults = sorted(Counter(child_indices).items())
        tree_records.append(
            {
                "idx": idx,
                "order": tree_order(t),
                "sigma": tree_symmetry(t),
                "gamma": tree_density(t),
                "level_seq": tree_to_level_sequence(t),
                "butcher": tree_to_butcher_str(t),
                "children": child_indices,
                "child_mults": [[c, m] for c, m in child_mults],
            }
        )

    # Exact modified equation substitution recursion:
    # u(t) = v(t) + sum_{non-trivial partitions} (1 / gamma(skeleton)) * prod_{f in forest} v(f)
    # => v(t) = u(t) - sum_{monomials} coeff * prod v(idx)^exp
    # Collect identical monomials (sorted tuple of (tree_idx, exp)) with exact Fraction coefficients.
    mod_eq_terms: List[List[dict]] = []
    for idx, t in enumerate(all_trees):
        if tree_order(t) == 1:
            mod_eq_terms.append([])
            continue
        monomials: Dict[Tuple[Tuple[int, int], ...], Fraction] = defaultdict(Fraction)
        for skel, forest in tree_partitions(t):
            # Trivial partition: no edges cut => skeleton = (), forest = (t,)
            if len(forest) == 1 and forest[0] == t:
                continue
            coeff = Fraction(1, tree_density(skel))
            f_counts = tuple(sorted(Counter(tree_to_idx[f] for f in forest).items()))
            monomials[f_counts] += coeff
        terms = []
        for mon, coeff in sorted(monomials.items()):
            if coeff != 0:
                terms.append(
                    {
                        "num": coeff.numerator,
                        "den": coeff.denominator,
                        "factors": [[ti, pw] for ti, pw in mon],
                    }
                )
        mod_eq_terms.append(terms)

    # Exact energy-preserving subspace & annihilators per order r = 1..max_order
    # Theorem 2 of Celledoni et al. (2010):
    # w_r(tau) := v(tau) / sigma(tau) must lie in span{ e_tau + (-1)^m e_{tau*(l)} }.
    # Therefore, for every annihilator row a in (span)^perp:
    #   sum_i a_i * (v(tau_i) / sigma(tau_i)) == 0.
    # We store BOTH:
    #   - annihilator_w: exact primitive integer rows acting on w = v / sigma
    #   - annihilator_v: exact primitive integer rows acting directly on v (by absorbing 1/sigma)
    order_slices: Dict[str, List[int]] = {}
    ep_info: Dict[str, dict] = {}
    for r in range(1, max_order + 1):
        T = trees_by_order[r]
        indices = [tree_to_idx[t] for t in T]
        order_slices[str(r)] = indices
        if r == 1:
            ep_info[str(r)] = {
                "num_trees": 1,
                "ep_dim": 1,
                "num_pep_conditions": 1,  # consistency v(bullet) = 1
                "annihilator_w": [],
                "annihilator_v": [],
                "annihilator_v_sparse": [],
            }
            continue
        local_idx = {t: i for i, t in enumerate(T)}
        span_rows: List[List[Fraction]] = []
        for i, t in enumerate(T):
            for t_star, m in ep_conjugates(t):
                row = [Fraction(0)] * len(T)
                row[i] += 1
                row[local_idx[t_star]] += (-1) ** m
                if any(x != 0 for x in row):
                    span_rows.append(row)
        R, _ = _rref_fraction(span_rows)
        ep_dim = len(R)
        null_basis = _nullspace_basis_fraction(span_rows, len(T))
        assert ep_dim + len(null_basis) == len(T)

        ann_w = [_clear_denominators_int(vec) for vec in null_basis]
        # Convert action on w_i = v_i / sigma_i to action directly on v_i:
        # sum_i ann_w[i] * v_i / sigma_i = 0
        ann_v = []
        ann_v_sparse = []
        sigmas = [tree_symmetry(t) for t in T]
        for vec_w in null_basis:
            vec_v = [vec_w[i] / Fraction(sigmas[i]) for i in range(len(T))]
            int_v = _clear_denominators_int(vec_v)
            ann_v.append(int_v)
            # Also store normalized exact rational weights (divide by L1/max or keep exact ints + scale)
            # For numerical residual scaling comparable to elementary weights, divide by lcm_norm:
            # Better: store exact integer row acting on v, AND the exact rational row acting on w = v/sigma!
            # Actually, w = v / sigma IS the exact physical coefficient of F_f(tau) in the modified ODE!
            # So r = (ann_w_unit) . (v / sigma) has direct physical meaning (magnitude of energy-violating vector field).
            sparse_w = [[indices[i], int(ann_w_row_val)] for i, ann_w_row_val in enumerate(_clear_denominators_int(vec_w)) if ann_w_row_val != 0]
            sparse_v = [[indices[i], int(val)] for i, val in enumerate(int_v) if val != 0]
            ann_v_sparse.append({"w_sparse": sparse_w, "v_sparse": sparse_v})

        ep_info[str(r)] = {
            "num_trees": len(T),
            "ep_dim": ep_dim,
            "num_pep_conditions": len(null_basis),
            "annihilator_w": ann_w,
            "annihilator_v": ann_v,
            "annihilator_sparse": ann_v_sparse,
        }

    return {
        "max_order": max_order,
        "num_trees": len(all_trees),
        "trees": tree_records,
        "order_slices": order_slices,
        "mod_eq_terms": mod_eq_terms,
        "ep_by_order": ep_info,
    }


def export_tables(out_path: str | Path, max_order: int = 8) -> dict:
    data = build_exact_tables(max_order=max_order)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    return data


if __name__ == "__main__":
    target = Path(__file__).parent / "tables_order8.json"
    data = export_tables(target, max_order=8)
    print(f"Exported exact B-series & PEP tables up to order {data['max_order']} ({data['num_trees']} trees) to {target}")
    cum_pep = 0
    for r in range(1, data["max_order"] + 1):
        info = data["ep_by_order"][str(r)]
        cum_pep += info["num_pep_conditions"]
        print(
            f"  Order {r}: |T_r|={info['num_trees']:3d}, EP_dim={info['ep_dim']:2d}, "
            f"new_PEP={info['num_pep_conditions']:2d}, cum_PEP={cum_pep:2d}"
        )

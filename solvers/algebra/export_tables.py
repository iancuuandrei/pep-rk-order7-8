"""
Export rooted trees (order <= 8 or 9) and the free-tree PEP equations E(T) in a flat text
format for the C++ engine (pep_engine.hpp).

  line 1:  NTREES
  NTREES lines:  order gamma nchild  (child_idx mult)*
  line:    NEQ
  NEQ lines:     r scale nmon  ( coeff nfac (tree_idx)* )*      name
"""
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from collections import Counter  # noqa: E402

from referee.bseries_exact import tree_density, tree_order  # noqa: E402
from solvers.algebra.free_trees import (  # noqa: E402
    E_poly,
    free_str,
    is_superfluous,
    free_trees,
    rooted,
)


def has_pendant_path(T) -> bool:
    """Some leaf is adjacent to a vertex of degree two (T != P3 counts as reduced star K_1,2)."""
    from solvers.algebra.free_trees import _adj

    adj = _adj(T)
    if len(adj) <= 3:
        return False
    return any(len(a) == 1 and len(adj[a[0]]) == 2 for a in adj)


def has_cherry_branch(T) -> bool:
    """Some vertex has exactly two leaf neighbours and exactly one further (non-leaf) neighbour."""
    from solvers.algebra.free_trees import _adj

    adj = _adj(T)
    for a in adj:
        lv = sum(1 for w in a if len(adj[w]) == 1)
        if len(a) == 3 and lv == 2:
            return True
    return False


def main(max_order: int = 8, out: str = "tables.txt") -> None:
    trees, idx = rooted(max_order)
    lines = [str(len(trees))]
    for t in trees:
        cm = sorted(Counter(idx[c] for c in t).items())
        lines.append(
            f"{tree_order(t)} {tree_density(t)} {len(cm)} " + " ".join(f"{c} {m}" for c, m in cm)
        )
    eqs = []
    for r in range(2, max_order + 1):
        for T in free_trees(r + 1):
            if is_superfluous(T):
                continue
            P = E_poly(T)
            scale = 1.0 / math.sqrt(sum(float(c) ** 2 for m, c in P.items() if len(m) == 1))
            body = " ".join(f"{int(c)} {len(m)} " + " ".join(map(str, m)) for m, c in sorted(P.items()))
            # P: pendant path of length 2;  Q: no such path but a cherry branch [t,t];  R: neither
            flag = "P" if has_pendant_path(T) else "Q" if has_cherry_branch(T) else "R"
            eqs.append(f"{r} {scale:.17g} {len(P)} {body} {flag}:{free_str(T)}")
    lines.append(str(len(eqs)))
    lines.extend(eqs)
    (HERE / out).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {HERE/out}: {len(trees)} trees, {len(eqs)} PEP equations")


if __name__ == "__main__":
    main()

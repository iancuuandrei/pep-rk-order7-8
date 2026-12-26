"""At a double root the critical coordinate y is known only to ~sqrt(residual): rooted-tree conditions of size ~1e-15
(neither ~1e-31 nor O(1)) are the hidden structure that vanishes linearly in y."""
import sys, mpmath as mp
from hend import rd
from functools import lru_cache
mp.mp.dps = 40
@lru_cache(None)
def trees(n):                       # rooted trees as sorted tuples of children
    if n == 1: return [()]
    out = set()
    def forests(m, mx):
        if m == 0: yield (); return
        for k in range(min(m, mx), 0, -1):
            for t in trees(k):
                for f in forests(m-k, k):
                    yield tuple(sorted((t,)+f))
    for f in forests(n-1, n-1): out.add(f)
    return sorted(out)
def size(t): return 1 + sum(size(u) for u in t)
def gam(t):
    g = size(t)
    for u in t: g *= gam(u)
    return g
def show(t):                        # tau products: c^k compressed
    k = sum(1 for u in t if u == ()); r = [show(u) for u in t if u != ()]
    return ("c%d" % k if k > 1 else "c" if k == 1 else "") + "".join("[%s]" % v for v in r)
def weights(A, b, s, N=8):
    memo = {(): [mp.mpf(1)]*s}
    def st(t):                      # stage vector of tree t (product over children of A*child)
        if t in memo: return memo[t]
        v = [mp.mpf(1)]*s
        for u in t:
            w = av(u); v = [x*y for x, y in zip(v, w)]
        memo[t] = v; return v
    mem2 = {}
    def av(u):
        if u not in mem2:
            w = st(u); mem2[u] = [mp.fsum(A[i, j]*w[j] for j in range(i)) for i in range(s)]
        return mem2[u]
    return {t: mp.fsum(b[i]*st(t)[i] for i in range(s)) - mp.mpf(1)/gam(t) for n in range(1, N+1) for t in trees(n)}
if __name__ == "__main__":
    fn, s, k = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    r, A, b = rd(fn, s)[k]
    W = weights(A, b, s)
    print("point %d residual %.1e;  rooted trees %d" % (k, r, len(W)))
    cls = {"exact": [], "hidden": [], "free": []}
    for t, v in W.items():
        a = abs(v); cls["exact" if a < 1e4*r else "hidden" if a < 1e-9 else "free"].append((t, v))
    for n in range(1, 9): print("  order %d:" % n, {k: sum(1 for t, v in l if size(t) == n) for k, l in cls.items()})
    for t, v in cls["hidden"]: print("   hidden  %-28s order %d  %.3e" % (show(t), size(t), float(v)))
    if len(sys.argv) > 4:
        for t, v in cls["free"]: print("   free    %-28s order %d  %.6e" % (show(t), size(t), float(v)))

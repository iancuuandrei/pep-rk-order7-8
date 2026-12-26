"""Which simplifying assumptions do exact solutions satisfy?  per-stage residuals of C(k), D(1), D(2) and sparsity."""
import sys, json, numpy as np
np.set_printoptions(linewidth=230, precision=4, suppress=True)
def ok(r):
    try:
        n = r["s"]; A, b = r["A"], r["b"]
        if len(A) != n or len(b) != n or any(len(row) != n for row in A): return False
        c = [sum(float(v) for v in row) for row in A]; bf = [float(v) for v in b]
        return all(abs(sum(bi*ci**k for bi, ci in zip(bf, c)) - 1/(k+1)) < 1e-9 for k in range(r["p"])) and r["res_max"] < 1e-28
    except Exception: return False
def load(fn):
    """records of one JSONL file, or of all files pool/sol_S_P_Q*.jsonl when given a prefix such as pool/sol_8_4_7"""
    import glob
    out, bad = [], 0
    for f in ([fn] if fn.endswith(".jsonl") else sorted(glob.glob(fn + ".jsonl") + glob.glob(fn + ".*.jsonl"))):
        for l in open(f, encoding="utf-8", errors="replace"):
            try: r = json.loads(l)
            except json.JSONDecodeError: bad += 1; continue
            if ok(r): out.append(r)
            else: bad += 1
    if bad: print("   (%s: dropped %d corrupted lines)" % (fn, bad))
    return out
def sig(r, tol=1e-9):
    A = np.array([[float(v) for v in row] for row in r["A"]]); b = np.array([float(v) for v in r["b"]]); s = len(b)
    c = A.sum(1); f = lambda v: "".join("." if abs(z) < tol else "x" for z in v)
    C2 = A@c - c**2/2; C3 = A@c**2 - c**3/3; C4 = A@c**3 - c**4/4
    D1 = b@A - b*(1-c); D2 = (b*c)@A - b*(1-c**2)/2; D3 = (b*c*c)@A - b*(1-c**3)/3
    return A, b, c, dict(b=f(b), C2=f(C2), C3=f(C3), C4=f(C4), D1=f(D1), D2=f(D2), c1="".join("1" if abs(z-1)<tol else "." for z in c), A2=f(A[:,1]), A3=f(A[:,2]))
if __name__ == "__main__":
    from collections import Counter
    for fn in sys.argv[1:]:
        rs = load(fn); cnt = Counter(); ex = {}
        for r in rs:
            A, b, c, d = sig(r); k = (r["solution_manifold_dim"],) + tuple(d.items()); cnt[k] += 1
            if k not in ex or r["max_coeff"] < ex[k]["max_coeff"]: ex[k] = r
        print("==", fn, len(rs), "solutions;", len(cnt), "signatures   (x = violated / nonzero, one char per stage)")
        for k, n in cnt.most_common(8): print(f"  {n:4d}x dim={k[0]} " + " ".join(f"{a}:{v}" for a, v in k[1:]), " maxc=%.2f I/s=%.3f" % (ex[k]["max_coeff"], ex[k]["I_stab_per_s"]))

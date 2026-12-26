"""
Structural census of every converged method in results/raw/* (read-only, all islands), q>=6.

classes   deformed : A c = beta c(c-c2) on all stages and A^T b = -2 beta b(c-c_s)            (Theorem 2, p=2)
          C2D1-k3  : C(2) on stages >=3, D(1), b2=b3=0, a_i2=0 (i>=4)
          C2D1-k2  : C(2) on stages >=3, D(1), b2=0
          tied     : C(2) on stages >=3, b2=0, D := b-bc-A^T b = kappa (e_s-e_j), c_s=c_j    (Theorem 9)
          C2D1-k3g : b2=b3=0, D(1), C(2) only on stages >=4  (= C2D1-k3 in another gauge (c2,c3), Theorem 10)
          tie      : C(2) on stages >=3, D = kappa (e_a-e_j), c_a=c_j, a not the last stage
          dd       : C(2) on stages >=3, D nonzero on >= q distinct nodes (Theorem 9a: needs s>q)
          C2-other : C(2), but D is something else
          none     : C(2) fails somewhere on stages >=3
For the tied class the script also verifies
          a_s = a_j + Dhat/b_s,   Dhat = D(1)-defect of the merged (s-1)-stage method,
          the classical order of the merged method, and that the split b_s is a free parameter (referee, mp).
"""
import collections
import glob
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from referee.oracle import detect_orders, evaluate_bseries_mpmath  # noqa: E402


def load(f):
    try:
        d = json.load(open(f))
        s = d["s"]
        if d["q"] < 6 or float(d.get("res_max", 1)) > 1e-20:
            return None
        A = np.zeros((s, s))
        for i, r in enumerate(d["A"]):
            for j, v in enumerate(r[:s]):
                A[i, j] = float(v)
        return d, A, np.array([float(v) for v in d["b"]])
    except Exception:
        return None


def classify(A, b, tol=1e-9):
    s, c = len(b), A.sum(1)
    C2, D = A @ c - c**2 / 2, b - b * c - A.T @ b
    big = max(1.0, abs(A).max(), abs(b).max()) ** 2
    t = tol * big
    if abs(1 - c[1]) > 1e-6:
        be = 1 / (2 * (1 - c[1]))
        if abs(A @ c - be * c * (c - c[1])).max() < t and abs(A.T @ b + 2 * be * b * (c - c[-1])).max() < t and abs(c[1]) > 1e-6:
            return "deformed", None
    if abs(C2[2:]).max() > t:
        if abs(D).max() < t and abs(b[1]) < t and abs(b[2]) < t and abs(C2[3:]).max() < t:
            return "C2D1-k3g", None
        return "none", None
    if abs(D).max() < t:
        k3 = abs(b[2]) < t and abs(A[3:, 1]).max() < t
        return ("C2D1-k3" if k3 else "C2D1-k2"), None
    bad = [j for j in range(s) if abs(D[j]) > t]
    if len(bad) == 2 and bad[1] == s - 1 and abs(c[bad[0]] - c[-1]) < 1e-7 and abs(D[bad[0]] + D[-1]) < t:
        return "tied", bad[0]
    if len(bad) == 2 and abs(c[bad[0]] - c[bad[1]]) < 1e-7 and abs(D[bad[0]] + D[bad[1]]) < t:
        return "tie", tuple(j + 1 for j in bad)
    if len(set(np.round(c[bad], 6))) == len(bad) and len(bad) >= 7:
        return "dd", tuple(j + 1 for j in bad)
    return "C2-other", tuple(j + 1 for j in bad)


def tied_check(d, j, dps=60):
    """merge the last stage into stage j; verify the row formula and vary the split b_s."""
    with mp.workdps(dps):
        s = d["s"]
        A = [[mp.mpf(str(v)) for v in r] + [mp.mpf(0)] * (s - len(r)) for r in d["A"]]
        b = [mp.mpf(str(v)) for v in d["b"]]
        m = s - 1
        Ah = [r[:m] for r in A[:m]]
        bh = b[:m]
        bh[j] = bh[j] + b[m]
        ch = [mp.fsum(r) for r in Ah]
        Dh = [bh[i] * (1 - ch[i]) - mp.fsum(bh[k] * Ah[k][i] for k in range(m)) for i in range(m)]
        err = max(abs(A[m][i] - Ah[j][i] - Dh[i] / b[m]) for i in range(m))
        om = detect_orders(evaluate_bseries_mpmath(Ah, bh, max_order=8, dps=dps), tol=1e-20)
        res = []
        for t in ("0.5", "2", "-0.8"):
            bs = mp.mpf(t)
            B = [r + [mp.mpf(0)] for r in Ah] + [[Ah[j][i] + Dh[i] / bs for i in range(m)] + [mp.mpf(0)]]
            bb = list(bh) + [bs]
            bb[j] = bh[j] - bs
            res.append(detect_orders(evaluate_bseries_mpmath(B, bb, max_order=8, dps=dps), tol=1e-20))
        nz = [i + 1 for i in range(m) if abs(Dh[i]) > 1e-12]
        W = [mp.fprod(ch[i] - ch[k] for k in range(m) if k != i and k != 1) for i in range(m)]
        r = [Dh[i] * W[i] for i in range(m) if i != 1]
        dd = max(abs(v - r[0]) for v in r) / max(abs(r[0]), mp.mpf("1e-30"))
        return float(err), tuple(om), res, nz, float(dd), [round(float(v), 4) for v in ch], float(abs(Dh[1]))


def main():
    cnt, ex = collections.defaultdict(collections.Counter), {}
    for f in glob.glob(str(ROOT / "results" / "raw" / "*" / "*.json")):
        r = load(f)
        if r is None:
            continue
        d, A, b = r
        k = (d["s"], d["p"], d["q"])
        cl, info = classify(A, b)
        cnt[k][cl] += 1
        if cl in ("tied", "tie", "dd", "C2-other"):
            ex.setdefault((k, cl), []).append((f, info))
    print(f"{'target':12s} {'roots':>6s}  classes")
    for k in sorted(cnt, key=lambda k: (k[2], k[0], k[1])):
        print(f"{str(k):12s} {sum(cnt[k].values()):6d}  " + "  ".join(f"{c}:{n}" for c, n in cnt[k].most_common()))
    print("\ntied class: a_s = a_j + Dhat/b_s,  merged method = (s-1) stages")
    for (k, cl), L in sorted(ex.items(), key=lambda t: (t[0][0][2], t[0][0][0], t[0][0][1])):
        if cl == "tied":
            es, oms, spl, dds, d2 = [], collections.Counter(), collections.Counter(), [], []
            for f, j in L[:10]:
                e, om, res, nz, dd, ch, D2 = tied_check(json.load(open(f)), j)
                es.append(e), oms.update([om]), spl.update(tuple(o) for o in res), dds.append(dd), d2.append(D2)
            print(f"  {k}: {len(L)} roots, {min(len(L), 10)} checked: max |a_s-a_j-Dhat/b_s| = {max(es):.1e}; orders (p,q) of the merged method {dict(oms)}; orders after changing b_s: {dict(spl)};"
                  f" Dhat*W'(c) constant to {max(dds):.0e} (rel); |Dhat_2| <= {max(d2):.0e}")
        else:
            print(f"  {k}: {cl}, {len(L)} roots, violating columns {collections.Counter(i for _, i in L).most_common(4)}   e.g. {Path(L[0][0]).parent.name}/{Path(L[0][0]).name}")


if __name__ == "__main__":
    main()

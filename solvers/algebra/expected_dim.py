"""
Expected dimension of PEP(s,p,q) inside the generic relation classes (THEORY_REPORT, 7.1).

m4 = number of independent relations  sum r_tau phi(tau)=0  among the 7 trees of order 2..4.  The 7 x (s-1) matrix (phi_i(tau))
has rank 7-m4, so the genuine stratum has  dim S = s(s-1)/2 - m4 (s-8+m4).  D and #pi are computed by class_dim.count on stored
samples (logs/class_f4*_s.jsonl, logs/qclass_f4*_s.jsonl).  Samples with a duplicated stage (e.g. c_2=0: stage 2 = stage 1)
belong to components that are really methods with fewer stages; they are skipped.

    python expected_dim.py      -> logs/expected_dim.txt  (s m4 p q dimS d_k #E D #pi dim, #samples)
"""
import collections
import contextlib
import io
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import solvers.algebra.class_dim as cd  # noqa: E402


def genuine(A):
    s = len(A)
    F = cd.phis(A, 5).T
    F = F / np.maximum(1e-12, np.abs(F).max(0))
    return min(np.abs(F[i] - F[j]).max() for i in range(s) for j in range(i)) > 1e-3 and np.abs(A).max() < 50


def main():
    out = []
    for s in (7, 8, 9, 10, 11):
        for m4, tag in ((1, "f4"), (2, "f4x2"), (3, "f4x3")):
            As = []
            for pre in ("class", "qclass"):
                f = HERE / "logs" / f"{pre}_{tag}_{s}.jsonl"
                if f.exists():
                    for l in open(f):
                        z = json.loads(l)
                        x = [float(v) for v in z["x"]]
                        A = np.zeros((s, s))
                        for i in range(s):
                            for j in range(i):
                                A[i, j] = x[i * (i - 1) // 2 + j]
                        As.append(A)
            dS = s * (s - 1) // 2 - m4 * (s - 8 + m4)
            res = collections.defaultdict(collections.Counter)
            n = 0
            for A in As:
                if n >= 30:
                    break
                if not genuine(A):
                    continue
                _, d, _ = cd.relspaces(A)
                if d[4] != 8 - m4 or d[3] != 4 or d[6] != s:
                    continue
                n += 1
                for q in (7, 8):
                    for p in (3, 4) if q == 7 else (3, 4, 5):
                        f = io.StringIO()
                        with contextlib.redirect_stdout(f):
                            dim = cd.count(A, dS, p, q)
                        t = f.getvalue()
                        res[(p, q)][(tuple(d[k] for k in range(1, 7)), int(t.split(" D=")[1].split()[0]), int(t.split("#pi=")[1].split()[0]), dim)] += 1
            print(f"# s={s} m4={m4}: {len(As)} stored samples, {n} genuine")
            for (p, q), c in sorted(res.items(), key=lambda t: (t[0][1], t[0][0])):
                for (dk, D, npi, dim), k in c.most_common(2):
                    out.append((s, m4, p, q, dS, dk, cd.num_eq(p, q), D, npi, dim, k, n))
    with open(HERE / "logs" / "expected_dim.txt", "w") as fo:
        for r in out:
            l = " ".join(str(v).replace(" ", "") for v in r)
            print(l)
            fo.write(l + "\n")


if __name__ == "__main__":
    main()

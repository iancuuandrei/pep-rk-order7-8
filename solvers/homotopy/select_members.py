"""Pick representatives of a sampled family (those that pass the empirical screening, if a gate log exists) and write a finish.py spec.
usage: python select_members.py members_file.npy s p q struct strategy out_spec.json [n] [origin text]"""

import json
import sys
from pathlib import Path

import numpy as np

from engine import nvars
from optimize import istab

LOGS = Path(__file__).parent / "logs"


def pick(X, s, q, ok, n):
    m = np.abs(X[:, : nvars(s)]).max(1)
    I = np.array([istab(x[: nvars(s)], s, q) / s for x in X])
    idx = [i for i in range(len(X)) if ok[i]] or list(range(len(X)))
    keys = [lambda i: m[i], lambda i: -I[i], lambda i: -I[i] + 0.05 * m[i], lambda i: np.linalg.norm(X[i, : nvars(s)]), lambda i: -I[i] / m[i]]
    out = []
    r = 0
    while len(out) < min(n, len(idx)) and r < 50:
        for k in keys:
            for i in sorted(idx, key=k):
                if all(np.linalg.norm(X[i, : nvars(s)] - X[j, : nvars(s)]) > 0.02 for j in out):
                    out.append(i)
                    break
            if len(out) >= n:
                break
        r += 1
    return out, m, I


def main():
    f, s, p, q, kind, strat, spec = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6], sys.argv[7]
    n = int(sys.argv[8]) if len(sys.argv) > 8 else 5
    origin = sys.argv[9] if len(sys.argv) > 9 else ""
    X = np.atleast_2d(np.load(f))
    g = LOGS / f"gate_{f.stem}.json"
    ok = np.zeros(len(X), bool)
    if g.exists():
        for r in json.loads(g.read_text()):
            ok[r["row"]] = r["passed"]
    sel, m, I = pick(X, s, q, ok, n)
    for i in sel:
        print(f"  row {i}: max {m[i]:.3f} I/s {I[i]:.3f} empirical {bool(ok[i])}")
    e = [dict(npy=str(f.resolve()), row=int(i), s=s, p=p, q=q, struct=kind, strategy=strat, gate=True, extra=dict(origin=origin)) for i in sel]
    Path(spec).write_text(json.dumps(e), encoding="utf-8")


if __name__ == "__main__":
    main()

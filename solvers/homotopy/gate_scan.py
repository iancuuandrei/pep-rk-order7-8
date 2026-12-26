"""Screen solutions with the referee's own empirical tests (read-only use of referee.oracle).
usage: python gate_scan.py file.npy s q [nproc] [maxn] [systems]     rows hi|lo; output logs/gate_<stem>.json"""

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from catalog import dd_to_strings
from engine import nvars


def one(a):
    i, r, s, q, systems = a
    from referee.oracle import verify_empirical_odes_mp

    n = nvars(s)
    A, b = dd_to_strings(r[:n], r[n : 2 * n] if len(r) >= 2 * n else np.zeros(n), s)
    t = time.time()
    e = verify_empirical_odes_mp(A, b, expected_q=q, dps=50, systems=systems)
    d = {k: dict(passed=v["passed"], loc=v["local_slopes"][-1:], glob=v["global_slopes"][-1:], loc_err=v["local_errors"][-1], glob_err=v["global_errors"][-1])
         for k, v in e["systems"].items()}
    return i, e["passed"], d, float(np.abs(r[:n]).max()), time.time() - t


def main():
    f, s, q = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    maxn = int(sys.argv[5]) if len(sys.argv) > 5 else 1000
    systems = sys.argv[6].split(",") if len(sys.argv) > 6 else None
    X = np.atleast_2d(np.load(f))
    idx = np.unique(np.linspace(0, len(X) - 1, min(len(X), maxn)).astype(int))
    out = []
    with Pool(nproc) as pool:
        for i, ok, d, mx, dt in pool.imap_unordered(one, [(int(i), X[i], s, q, systems) for i in idx]):
            out.append(dict(row=i, passed=ok, max=mx, systems=d))
            print(f"  row {i:4d} max {mx:6.3f} passed {ok} " + "  ".join(
                f"{k}: loc {v['loc'][0] if v['loc'] else float('nan'):.2f} glob {v['glob'][0] if v['glob'] else float('nan'):.2f}{'' if v['passed'] else ' X'}" for k, v in d.items())
                + f" [{dt:.0f}s]", flush=True)
    (Path(__file__).parent / "logs" / f"gate_{f.stem}.json").write_text(json.dumps(out), encoding="utf-8")
    print(f"{sum(o['passed'] for o in out)} of {len(out)} pass the empirical ODE tests")


if __name__ == "__main__":
    main()

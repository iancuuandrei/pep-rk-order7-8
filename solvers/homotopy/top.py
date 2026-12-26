"""Extract the best distinct rows of optimisation logs.  usage: python top.py out.npy s q K key(I|max|mix) capmax log.json [log.json ...]"""
import json
import sys
from pathlib import Path

import numpy as np

from engine import nvars

out, s, q, K, key, cap = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], float(sys.argv[6])
R = [z for f in sys.argv[7:] for z in json.loads(Path(f).read_text(encoding="utf-8")) if z.get("F", 1) < 1e-24 and z["max"] <= cap]
R.sort(key={"I": lambda z: -z["I"], "max": lambda z: z["max"], "mix": lambda z: -z["I"] + 0.1 * z["max"]}[key])
sel = []
for z in R:
    x = np.array(z["x"])
    if all(np.linalg.norm(x[: nvars(s)] - y[: nvars(s)]) > 0.05 for y in sel):
        sel.append(x)
        print(f"  I/s {z['I']:.4f} max {z['max']:.3f} |x| {z['norm']:.2f} dim {z['dim']} {z['name']} {z['stage']}")
    if len(sel) >= K:
        break
np.save(out, np.array(sel))

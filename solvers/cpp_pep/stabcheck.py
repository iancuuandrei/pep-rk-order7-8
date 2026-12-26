"""Compare I_stab/s of the C++ routine with the referee's compute_exact_stability.   stabcheck.py n jsonl_or_prefix...
Needs build/stabtest_S_P_Q (bash build.sh S P Q stabtest)."""
import sys, os, json, random, subprocess
sys.dont_write_bytecode = True
ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, ROOT)
from concurrent.futures import ProcessPoolExecutor
import mpmath as mp
from simpl import load
def ref(r):
    from referee.oracle import compute_exact_stability
    s = r["s"]
    with mp.workdps(60):
        A = [[mp.mpf(v) for v in row] for row in r["A"]]; b = [mp.mpf(v) for v in r["b"]]; v = [mp.mpf(1)] * s; al = [mp.mpf(1)]
        for k in range(s):
            al.append(mp.fsum(b[i] * v[i] for i in range(s))); v = [mp.fsum(A[i][j] * v[j] for j in range(i)) for i in range(s)]
        return compute_exact_stability(al)["I_stab_per_stage"]
if __name__ == "__main__":
    n = int(sys.argv[1]); random.seed(5)
    for fn in sys.argv[2:]:
        R = load(fn); R = random.sample(R, n) if len(R) > n else R; s, p, q = R[0]["s"], R[0]["p"], R[0]["q"]
        tmp = "build/tmp/stab_%d_%d_%d.txt" % (s, p, q)
        with open(tmp, "w", newline="\n") as g:
            for r in R: g.write("0 " + " ".join([r["A"][i][j] for i in range(s) for j in range(i)] + r["b"]) + "\n")
        o = subprocess.run(["wsl", "-e", "bash", "-lc", "cd /mnt/d/pep-rk-arena/solvers/cpp_pep && build/stabtest_%d_%d_%d %s" % (s, p, q, tmp)], capture_output=True, text=True).stdout.split()
        mine = [float(v) for v in o]
        with ProcessPoolExecutor(16) as ex: rf = list(ex.map(ref, R, chunksize=8))
        bad = [(m, f, r["I_stab_per_s"]) for m, f, r in zip(mine, rf, R) if abs(m - min(f, 2.0)) > 1e-6]
        old = sum(abs(r["I_stab_per_s"] - min(f, 2.0)) > 1e-6 for f, r in zip(rf, R))
        print("%s: %d records, new routine differs from referee on %d, stored json value differs on %d" % (fn, len(R), len(bad), old))
        for z in bad[:8]: print("   mine %.10f referee %.10f json %.10f" % z)

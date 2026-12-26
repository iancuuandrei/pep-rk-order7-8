"""Engine validation: residual vs numpy reference, Jacobian vs finite differences,
row space vs arena/polisher.py, extra rows, quad polish, throughput."""
import sys, time
import numpy as np
from engine import *
from pep_tables import reference_residual
from arena.polisher import eval_residual_and_jacobian_f64

rng = np.random.default_rng(1)
for (s, p, q) in [(5, 2, 6), (7, 3, 7), (8, 4, 7), (10, 4, 8), (12, 5, 8)]:
    P = PEP(p, q); n = nvars(s)
    x = rng.normal(size=n) * 0.5
    ex = Extra(s, wD1=0.7, wC={2: {i: 1.3 for i in range(2, s)}, 3: {s - 1: 0.5}}, K=rng.normal(size=(2, n)), rhs=[0.3, -0.2])
    F, J = P.eval(x, s, ex)
    F0 = reference_residual(x, s, P.tab)
    h = 1e-6; Jn = np.zeros_like(J)
    for k in range(n):
        e = np.zeros(n); e[k] = h
        Jn[:, k] = (P.eval(x + e, s, ex, jac=False) - P.eval(x - e, s, ex, jac=False)) / (2 * h)
    print(f"(s,p,q)=({s},{p},{q}) rows={len(F)} |F-Fref|={abs(F[:P.m]-F0).max():.1e} |J-Jfd|/|J|={abs(J-Jn).max()/abs(J).max():.1e}")

# at an exact solution the row spaces of the two formulations must coincide
for name, p, q in [("Butcher97_sqrt21", 4, 7), ("CooperVerner8b", 4, 8), ("DOP853", 5, 8)]:
    x, s, m = load_baseline(name)
    F, J = PEP(p, q).eval(x, s)
    r, Jr = eval_residual_and_jacobian_f64(x, s, p, q)
    a, b, c = (np.linalg.matrix_rank(M, tol=1e-8 * np.linalg.norm(M, 2)) for M in (J, Jr, np.vstack([J, Jr])))
    print(f"{name}: |F|={abs(F).max():.1e} |ref|={abs(r).max():.1e} rank engine={a} referee={b} stacked={c} eqs={len(F)} vars={nvars(s)}")

x, s, m = load_baseline("Butcher97_sqrt21")
hi, lo, hist = PEP(7, 7).polish_quad(x, s)
print("quad polish history:", ["%.1e" % v for v in hist])

for (s, p, q, N) in [(8, 4, 7, 20000), (10, 4, 8, 2000), (12, 4, 8, 2000)]:
    t = time.time()
    X, info = PEP(p, q).random(s, N, seed=3, maxit=150, nthreads=NTHREADS)
    dt = time.time() - t
    print(f"bench ({s},{p},{q}): {N} starts {dt:.2f}s, {info['iters']/dt/1e3:.0f}k it/s total, conv={info['nconv']}")

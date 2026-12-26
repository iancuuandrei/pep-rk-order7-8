"""
Bank candidates:  read raw double-precision solutions (jsonl from hunt.exe), polish them in
80-digit arithmetic, check them with the read-only referee, and write
results/raw/algebra/PEP_{s}_{p}_{q}_{strategy}_{hash}.json.

The mp polisher here uses the free-tree equations (Theorem 1) with adjoint gradients and takes
minimum-norm Gauss-Newton steps from a rank-revealing SVD/QR, so it converges quadratically on
positive-dimensional solution families where the plain Jacobian is rank deficient.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from referee.oracle import (  # noqa: E402
    certify_candidate,
    detect_orders,
    evaluate_bseries_mpmath,
    verify_lock,
)

OUTDIR = ROOT / "results" / "raw" / "algebra"


# ----------------------------------------------------------------------- tables
class Tab:
    def __init__(self, path=HERE / "tables.txt"):
        L = Path(path).read_text().split("\n")
        n = int(L[0])
        self.order, self.gamma, self.ch = [], [], []
        for ln in L[1 : n + 1]:
            f = list(map(int, ln.split()))
            self.order.append(f[0])
            self.gamma.append(f[1])
            self.ch.append([(f[3 + 2 * k], f[4 + 2 * k]) for k in range(f[2])])
        m = int(L[n + 1])
        self.eq = []
        for ln in L[n + 2 : n + 2 + m]:
            tk = ln.split()
            r, nm = int(tk[0]), int(tk[2])
            pos, mons = 3, []
            for _ in range(nm):
                c, nf = int(tk[pos]), int(tk[pos + 1])
                mons.append((c, list(map(int, tk[pos + 2 : pos + 2 + nf]))))
                pos += 2 + nf
            self.eq.append((r, mons, tk[pos]))


TAB = Tab()


def aidx(i, j):
    return i * (i - 1) // 2 + j


def eval_mp(x, s, p, q, jac=True, cons=None):
    """Residual and Jacobian (object arrays of mpf) of the plain PEP system + optional constraints."""
    nA = s * (s - 1) // 2
    n = nA + s
    zero, one = mp.mpf(0), mp.mpf(1)
    A = np.full((s, s), zero, dtype=object)
    for i in range(s):
        for j in range(i):
            A[i, j] = x[aidx(i, j)]
    b = np.array(x[nA : nA + s], dtype=object)
    N = sum(1 for o in TAB.order if o <= q)
    phi, Aphi, u = [], [], []
    ones = np.array([one] * s, dtype=object)
    for t in range(N):
        v = ones.copy()
        for c, m in TAB.ch[t]:
            v = v * Aphi[c] ** m
        phi.append(v)
        Aphi.append(A.dot(v))
        u.append(b.dot(v))
    du = None
    if jac:
        du = np.full((N, n), zero, dtype=object)

        def rec(t, a, g):
            ch = TAB.ch[t]
            for k, (c, m) in enumerate(ch):
                w = a * m * Aphi[c] ** (m - 1)
                for l, (c2, m2) in enumerate(ch):
                    if l != k:
                        w = w * Aphi[c2] ** m2
                ph = phi[c]
                for i in range(1, s):
                    if w[i] != 0:
                        o = aidx(i, 0)
                        g[o : o + i] += w[i] * ph[:i]
                if TAB.ch[c]:
                    rec(c, w.dot(A), g)

        for t in range(N):
            du[t, nA : nA + s] = phi[t]
            rec(t, b, du[t])
    res, J = [], []
    for t in range(N):
        if TAB.order[t] <= p:
            res.append(u[t] - one / TAB.gamma[t])
            if jac:
                J.append(du[t].copy())
    for r, mons, _ in TAB.eq:
        if not (p < r <= q):
            continue
        val = zero
        row = np.full(n, zero, dtype=object)
        for c, f in mons:
            pr = mp.mpf(c)
            for t in f:
                pr *= u[t]
            val += pr
            if jac:
                for k in range(len(f)):
                    o = mp.mpf(c)
                    for l in range(len(f)):
                        if l != k:
                            o *= u[f[l]]
                    row = row + o * du[f[k]]
        res.append(val)
        J.append(row)
    if cons is not None:
        cr, cJ = cons(A, b, s)
        res.extend(cr)
        J.extend(cJ)
    return res, J


def min_norm_step(J, r, rank):
    """Minimum-norm least-squares step with prescribed rank through column-pivoted MGS (mp)."""
    m, n = len(J), len(J[0])
    M = np.array(J, dtype=object)  # m x n
    R = np.array([-z for z in r], dtype=object)
    # orthonormal basis of the row space (rank vectors) by pivoted MGS on rows
    rows = [M[i].copy() for i in range(m)]
    rhs = list(R)
    Q, y = [], []
    act = list(range(m))
    norms = {i: mp.sqrt(rows[i].dot(rows[i])) for i in act}
    for _ in range(min(rank, m, n)):
        k = max(act, key=lambda i: norms[i])
        nn = mp.sqrt(rows[k].dot(rows[k]))
        qk = rows[k] / nn
        yk = rhs[k] / nn
        act.remove(k)
        Q.append(qk)
        y.append(yk)
        for i in act:
            a = rows[i].dot(qk)
            rows[i] = rows[i] - a * qk
            rhs[i] = rhs[i] - a * yk
            norms[i] = mp.sqrt(rows[i].dot(rows[i]))
    dx = sum((y[k] * Q[k] for k in range(len(Q))), np.array([mp.mpf(0)] * n, dtype=object))
    return dx


def polish(x, s, p, q, dps=80, tol=1e-60, maxit=25, rank=None, verbose=False, cons=None):
    with mp.workdps(dps + 10):
        x = np.array([mp.mpf(repr(float(v))) if isinstance(v, float) else mp.mpf(v) for v in x], dtype=object)
        hist = []
        for it in range(maxit):
            r, J = eval_mp(x, s, p, q, True, cons)
            rm = max(abs(z) for z in r)
            hist.append(float(mp.log10(rm)) if rm > 0 else -999)
            if verbose:
                print(f"    it {it} res {mp.nstr(rm, 5)}")
            if rm < tol:
                break
            if rank is None:
                Jf = np.array([[float(z) for z in row] for row in J])
                sv = np.linalg.svd(Jf, compute_uv=False)
                rank = int((sv > 1e-10 * sv[0]).sum())
            dx = min_norm_step(J, r, rank)
            x = x + dx
        r, _ = eval_mp(x, s, p, q, False, cons)
        rm = max(abs(z) for z in r)
        l2 = mp.sqrt(sum(z * z for z in r))
        return x, float(rm), float(l2), rank, hist


def to_tableau(x, s, digits=60):
    nA = s * (s - 1) // 2
    A = [[mp.nstr(x[aidx(i, j)], digits) if j < i else "0" for j in range(s)] for i in range(s)]
    b = [mp.nstr(x[nA + i], digits) for i in range(s)]
    return A, b


def save_candidate(A, b, p, q, strategy, extra=None, empirical=False, outdir=OUTDIR, tol=1e-30):
    """Referee check + write JSON.  A, b are strings/mpf."""
    outdir.mkdir(parents=True, exist_ok=True)
    s = len(b)
    ev = evaluate_bseries_mpmath(A, b, max_order=8, dps=80)
    pd, qd = detect_orders(ev, tol=tol)
    res = [ev["classical_max_by_order"][r] for r in range(1, p + 1)] + [
        max(ev["pep_max_by_order"][r], ev["pep_raw_max_by_order"][r]) for r in range(1, q + 1)
    ]
    l2 = math.sqrt(
        sum(ev["classical_l2_by_order"][r] ** 2 for r in range(1, p + 1))
        + sum(ev["pep_l2_by_order"][r] ** 2 for r in range(1, q + 1))
    )
    st = ev["stability"]
    rec = {
        "s": s,
        "p": pd if pd >= p and qd >= q else p,
        "q": qd if pd >= p and qd >= q else q,
        "strategy": strategy,
        "res_max": max(res),
        "res_l2": l2,
        "max_coeff": max(ev["max_abs_A"], ev["max_abs_b"]),
        "I_stab_per_s": st["I_stab_per_stage"],
        "R_stab_per_s": st["R_stab_per_stage"],
        "c_min": ev["c_min"],
        "c_max": ev["c_max"],
        "b_l1": ev["b_l1"],
        "err_classical_next": ev["classical_l2_by_order"].get(pd + 1),
        "err_pep_next": ev["pep_l2_by_order"].get(qd + 1),
        "referee_orders_tol1e-30": [pd, qd],
        "A": A,
        "b": b,
    }
    if empirical:
        cert = certify_candidate(A, b, target_p=rec["p"], target_q=rec["q"], run_empirical=True)
        rec["certified_full"] = cert["certified"]
        rec["empirical_passed"] = cert["empirical_passed"]
    if extra:
        rec.update(extra)
    h = hashlib.sha256(json.dumps([A, b]).encode()).hexdigest()[:10]
    f = outdir / f"PEP_{s}_{rec['p']}_{rec['q']}_{strategy}_{h}.json"
    f.write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return rec, f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jsonl")
    ap.add_argument("--strategy", default=None)
    ap.add_argument("--maxcoeff", type=float, default=8.0)
    ap.add_argument("--limit", type=int, default=12)
    ap.add_argument("--empirical", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    assert verify_lock(), "referee lock broken"
    sols = [json.loads(l) for l in open(a.jsonl) if l.strip()]
    sols = [z for z in sols if z["max"] <= a.maxcoeff]
    sols.sort(key=lambda z: z["max"])
    seen = []
    k = 0
    for z in sols:
        if k >= a.limit:
            break
        s, p, q = z["s"], z["p"], z["q"]
        nA = s * (s - 1) // 2
        x0 = z["x"][: nA + s]
        fp = np.array(sorted(x0[nA:]))
        if any(np.abs(fp - g).max() < 1e-4 for g in seen):
            continue
        seen.append(fp)
        x, rm, l2, rank, hist = polish(x0, s, p, q, verbose=a.verbose)
        A, b = to_tableau(x, s)
        rec, f = save_candidate(A, b, p, q, a.strategy or z["struct"], empirical=a.empirical,
                                extra={"jacobian_rank_plain": rank, "family_dim": nA + s - rank})
        k += 1
        print(f"{f.name}: res={rec['res_max']:.1e} max={rec['max_coeff']:.3f} I/s={rec['I_stab_per_s']:.3f} "
              f"orders={rec['referee_orders_tol1e-30']} rank={rank}/{nA+s} log10res={[round(h) for h in hist]}"
              + (f" cert={rec.get('certified_full')}" if a.empirical else ""))


if __name__ == "__main__":
    main()

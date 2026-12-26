"""
Bank candidates of structured / singular families (chord-Newton in 80-digit arithmetic).

Many PEP families are singular points of the plain system (Theorem 3: E(r.r')=pi(r)pi(r') has a
double zero), so plain Newton converges only linearly.  Here the plain equations are completed by
  * the structure tokens (def2, dd1, c2, d1, b2, b3, ai2, ...), and
  * the square regularisation   y . phi(tau) = pi(tau),  |tau| <= kpi,   y in R^s extra unknowns.
The Jacobian is taken once by central differences in high precision (error ~1e-40), its
pseudo-inverse in double precision, and the residual is iterated in mp arithmetic (chord method:
every sweep gains ~10 digits).

usage:  python bank_reg.py file.jsonl --struct def2+dd1+pi5 --strategy NAME [--empirical]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB, aidx, save_candidate, to_tableau, verify_lock  # noqa: E402


def residual(z, s, p, q, tok, kpi):
    """full residual vector (object array of mpf) for z = (A strictly lower, b, y)."""
    nA = s * (s - 1) // 2
    A = [[z[aidx(i, j)] if j < i else mp.mpf(0) for j in range(s)] for i in range(s)]
    b = z[nA : nA + s]
    y = z[nA + s :]
    one = mp.mpf(1)
    N = sum(1 for o in TAB.order if o <= q)
    Aphi, u, out, pic = [], [], [], []
    for t in range(N):
        v = [one] * s
        pi = one
        for c, m in TAB.ch[t]:
            a = Aphi[c]
            for _ in range(m):
                v = [x * w for x, w in zip(v, a)]
                pi *= u[c]
        Aphi.append([mp.fdot(A[i][:i], v[:i]) if i else mp.mpf(0) for i in range(s)])
        u.append(mp.fdot(b, v))
        if TAB.order[t] <= p:
            out.append(u[t] - one / TAB.gamma[t])
        if kpi and TAB.order[t] <= kpi:
            pic.append(mp.fdot(y, v) - pi)
    for r, mons, _ in TAB.eq:
        if p < r <= q:
            val = mp.mpf(0)
            for cf, f in mons:
                pr = mp.mpf(cf)
                for t in f:
                    pr *= u[t]
                val += pr
            out.append(val)
    npl = len(out)
    c = [mp.fsum(A[i]) for i in range(s)]
    Ac = [mp.fdot(A[i][:i], c[:i]) if i else mp.mpf(0) for i in range(s)]

    def At(w):
        return [mp.fdot([w[i] for i in range(j + 1, s)], [A[i][j] for i in range(j + 1, s)]) if j < s - 1 else mp.mpf(0) for j in range(s)]

    if "c2" in tok:
        out += [Ac[i] - c[i] ** 2 / 2 for i in range(2, s)]
    if "def2" in tok:
        out += [2 * (1 - c[1]) * Ac[i] - c[i] * (c[i] - c[1]) for i in range(2, s)]
    if "d1" in tok:
        a = At(b)
        out += [a[j] - b[j] * (1 - c[j]) for j in range(s)]
    if "dd1" in tok:
        a = At(b)
        out += [(1 - c[1]) * a[j] + b[j] * (c[j] - 1 + c[1] / 2) for j in range(s)]
    if "b2" in tok:
        out.append(b[1])
    if "b3" in tok:
        out.append(b[2])
    if "ai2" in tok:
        out += [A[i][1] for i in range(3, s)]
    out += pic
    return out, npl


def polish_chord(x0, s, p, q, struct="none", kpi=0, dps=90, tol=1e-62, maxit=14, rcond=1e-10, verbose=False):
    tok = set(struct.split("+"))
    nA = s * (s - 1) // 2
    with mp.workdps(dps):
        z = [mp.mpf(v) if isinstance(v, str) else mp.mpf(repr(float(v))) for v in x0[: nA + s]]
        if kpi:  # initial y from double least squares
            z = z + [mp.mpf(0)] * s
            f0, _ = residual(z, s, p, q, tok, kpi)
            npi = sum(1 for o in TAB.order if o <= kpi)
            base = np.array([float(v) for v in f0[-npi:]])
            M = np.zeros((npi, s))
            for k in range(s):
                zz = list(z)
                zz[nA + s + k] = mp.mpf(1)
                fk, _ = residual(zz, s, p, q, tok, kpi)
                M[:, k] = np.array([float(v) for v in fk[-npi:]]) - base
            y = np.linalg.lstsq(M, -base, rcond=1e-9)[0]
            z = z[: nA + s] + [mp.mpf(repr(float(v))) for v in y]
        n = len(z)
        h = mp.mpf(10) ** (-25)

        def jac(z):
            J = []
            for k in range(n):
                zp, zm = list(z), list(z)
                zp[k] += h
                zm[k] -= h
                fp, _ = residual(zp, s, p, q, tok, kpi)
                fm, _ = residual(zm, s, p, q, tok, kpi)
                J.append([float((a - b) / (2 * h)) for a, b in zip(fp, fm)])
            return np.array(J).T

        hist, Pinv, rank, sv = [], None, None, None
        for it in range(maxit):
            f, npl = residual(z, s, p, q, tok, kpi)
            rm = max(abs(v) for v in f)
            hist.append(round(float(mp.log10(rm)), 1) if rm > 0 else -999)
            if verbose:
                print("   it", it, mp.nstr(rm, 5))
            if rm < tol:
                break
            if it < 2 or (len(hist) > 2 and hist[-1] > hist[-2] - 3):
                J = jac(z)
                D = 1 / np.maximum(np.linalg.norm(J, axis=1), 1e-30)
                U, sv, Vt = np.linalg.svd(D[:, None] * J, full_matrices=False)
                rank = int((sv > rcond * sv[0]).sum())
                Pinv = (Vt[:rank].T / sv[:rank]) @ U[:, :rank].T * D[None, :]
            e = int(mp.floor(mp.log10(rm)))
            sc = mp.mpf(10) ** e
            dz = -Pinv @ np.array([float(v / sc) for v in f])
            z = [a + mp.mpf(repr(float(d))) * sc for a, d in zip(z, dz)]
        f, npl = residual(z, s, p, q, tok, kpi)
        rm = max(abs(v) for v in f[:npl])
        return z[: nA + s], float(rm), n - rank, hist, sv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jsonl")
    ap.add_argument("--struct", default=None)
    ap.add_argument("--kpi", type=int, default=0)
    ap.add_argument("--strategy", default=None)
    ap.add_argument("--maxcoeff", type=float, default=8.0)
    ap.add_argument("--maxres", type=float, default=1e-8)
    ap.add_argument("--limit", type=int, default=12)
    ap.add_argument("--p", type=int, default=0)
    ap.add_argument("--rcond", type=float, default=1e-10)
    ap.add_argument("--empirical", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    assert verify_lock(), "referee lock broken"
    sols = [json.loads(l) for l in open(a.jsonl) if l.strip()]
    sols = [z for z in sols if z["max"] <= a.maxcoeff and z["res"] <= a.maxres]
    sols.sort(key=lambda z: z["max"])
    seen, k = [], 0
    for z in sols:
        if k >= a.limit:
            break
        s, p, q = z["s"], a.p or z["p"], z["q"]
        nA = s * (s - 1) // 2
        fp = np.array(sorted(float(v) for v in z["x"][nA : nA + s]))
        if any(np.abs(fp - g).max() < 1e-4 for g in seen):
            continue
        seen.append(fp)
        st = a.struct or z["struct"]
        x, rm, nul, hist, sv = polish_chord(z["x"], s, p, q, st, a.kpi, rcond=a.rcond, verbose=a.verbose)
        if rm > 1e-30:
            print(f"  skip: did not converge, res={rm:.1e} hist={hist}")
            continue
        A, b = to_tableau(x, s)
        rec, f = save_candidate(A, b, p, q, a.strategy or st, empirical=a.empirical,
                                extra={"structure": st, "family_dim": nul, "kpi": a.kpi})
        k += 1
        print(f"{f.name}: res={rec['res_max']:.1e} max={rec['max_coeff']:.3f} I/s={rec['I_stab_per_s']:.3f} "
              f"R/s={rec['R_stab_per_s']:.3f} c=[{rec['c_min']:.2f},{rec['c_max']:.2f}] orders={rec['referee_orders_tol1e-30']} family_dim={nul} log10res={hist}"
              + (f" cert={rec.get('certified_full')}" if a.empirical else ""))


if __name__ == "__main__":
    main()

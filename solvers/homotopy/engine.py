"""ctypes front end of pepcore.dll (build with build_engine.sh)."""

from __future__ import annotations

import ctypes as C
import json
import os
import sys
import threading
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
for p in (str(ROOT), str(HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)

from pep_tables import EquationTables  # noqa: E402

RAW_DIR = ROOT / "results" / "raw" / "homotopy"
NTHREADS = int(os.environ.get("PEP_THREADS", "12"))

_dll = C.CDLL(str(HERE / "pepcore.dll"))
_dp = np.ctypeslib.ndpointer(dtype=np.float64, flags="C")
_ip = np.ctypeslib.ndpointer(dtype=np.int32, flags="C")
_lp = np.ctypeslib.ndpointer(dtype=np.int64, flags="C")
_dll.pep_solve.restype = C.c_longlong
_dll.pep_random.restype = C.c_longlong


def set_qr(flag: bool) -> None:
    """True (default): Householder QR steps; False: normal equations (faster, loses sigma < 1e-8 sigma_max)"""
    _dll.pep_set_qr(C.c_int(int(flag)))


def nvars(s: int) -> int:
    return s * (s + 1) // 2


def ia(i: int, j: int) -> int:
    """index of A[i,j] (0-based, j<i) in the unknown vector"""
    return i * (i - 1) // 2 + j


def ib(s: int, i: int) -> int:
    return s * (s - 1) // 2 + i


def unpack(x: np.ndarray, s: int) -> Tuple[np.ndarray, np.ndarray]:
    A = np.zeros((s, s))
    k = 0
    for i in range(1, s):
        A[i, :i] = x[k : k + i]
        k += i
    return A, np.array(x[k : k + s])


def pack(A, b) -> np.ndarray:
    s = len(b)
    return np.array([float(A[i][j]) for i in range(1, s) for j in range(i)] + [float(v) for v in b])


def _ptr(a, ty):
    return None if a is None else a.ctypes.data_as(C.POINTER(ty))


class Extra:
    """Optional rows appended to the PEP system.

    wD1        weight of  sum_i b_i a_ij = b_j (1 - c_j)
    wC         {k: {stage: weight}} for sum_j a_ij c_j^(k-1) = c_i^k/k   (0-based stages)
    K, rhs     linear rows K x = rhs (rhs broadcast or per start)
    fixed      indices of unknowns kept at their starting value
    kappa      replace D(1)/C(2) by the kappa-modified pair satisfied by the p=2 families,
               A c = c^2/2 - kappa c(1-c),  b^T A = b^T((1-c) + kappa(1-2c)),  kappa = c_2/(2(1-c_2))
    """

    def __init__(self, s, wD1=0.0, wC=None, K=None, rhs=None, fixed=None, kappa=False):
        n = nvars(s)
        self.s = s
        self.wD1 = float(wD1)
        self.kap = int(bool(kappa))
        w = np.zeros((3, s))
        for k, d in (wC or {}).items():
            for i, v in d.items():
                w[k - 2, i] = v
        self.wC = np.ascontiguousarray(w) if w.any() else None
        self.K = None if K is None else np.ascontiguousarray(np.atleast_2d(K), dtype=np.float64)
        self.nlin = 0 if self.K is None else self.K.shape[0]
        self.rhs = None if rhs is None else np.atleast_1d(np.asarray(rhs, dtype=np.float64))
        self.fixed = None
        if fixed is not None and len(fixed):
            f = np.zeros(n, dtype=np.int32)
            f[list(fixed)] = 1
            self.fixed = f

    def rhs_for(self, nstart):
        if self.nlin == 0:
            return None
        r = self.rhs if self.rhs is not None else np.zeros(self.nlin)
        if r.ndim == 1:
            r = np.broadcast_to(r, (nstart, self.nlin))
        return np.ascontiguousarray(r, dtype=np.float64)


class PEP:
    _cache: Dict[Tuple[int, int], "PEP"] = {}
    _lock = threading.Lock()

    def __new__(cls, p, q):
        with cls._lock:
            if (p, q) not in cls._cache:
                o = super().__new__(cls)
                o._init(p, q)
                cls._cache[(p, q)] = o
        return cls._cache[(p, q)]

    def _init(self, p, q):
        self.p, self.q = p, q
        t = self.tab = EquationTables(p, q)
        tnum, tden, cnum, cden, scale = [], [], [], [], []
        for lab, r, const, terms in t.exact_eqs:
            for c, m in terms:
                tnum.append(float(c.numerator))
                tden.append(float(c.denominator))
            cnum.append(float(const.numerator))
            cden.append(float(const.denominator))
        # row scales: same normalisation as the float tables
        for e in range(t.m):
            k = t.eq_off[e]
            c = Fraction(int(tnum[k]), int(tden[k]))
            scale.append(t.tcoef[k] / float(c))
        self.scale = np.array(scale, dtype=np.float64)
        arr = lambda v: np.ascontiguousarray(np.array(v, dtype=np.float64))
        a = [arr(tnum), arr(tden), arr(cnum), arr(cden), arr(scale)]
        self.m = t.m
        i = lambda v: v.astype(np.int32).ctypes.data_as(C.POINTER(C.c_int))
        ints = [t.rest, t.child, t.cpar, t.ctree, t.cneed, t.pair_off, t.pctx, t.psig]
        ints = [np.ascontiguousarray(v, dtype=np.int32) for v in ints]
        eo, fo, fi = (np.ascontiguousarray(v, dtype=np.int32) for v in (t.eq_off, t.foff, t.fidx))
        pm = np.ascontiguousarray(t.pmul)
        self.h = _dll.pep_make_tables(
            C.c_int(t.nt), C.c_int(t.nc), C.c_int(t.m), *[_ptr(v, C.c_int) for v in ints],
            _ptr(pm, C.c_double), _ptr(eo, C.c_int), _ptr(fo, C.c_int), _ptr(fi, C.c_int),
            *[_ptr(v, C.c_double) for v in a])

    # -- evaluation ---------------------------------------------------------
    def eval(self, x, s, ex: Optional[Extra] = None, jac=True):
        ex = ex or Extra(s)
        n = nvars(s)
        x = np.ascontiguousarray(x, dtype=np.float64)
        cap = self.m + ex.nlin + 5 * s
        F = np.zeros(cap)
        J = np.zeros((cap, n)) if jac else None
        rl = ex.rhs_for(1)
        M = _dll.pep_eval(C.c_int(self.h), C.c_int(s), _ptr(x, C.c_double), C.c_double(ex.wD1), C.c_int(ex.kap),
                          _ptr(ex.wC, C.c_double), C.c_int(ex.nlin), _ptr(ex.K, C.c_double),
                          _ptr(rl, C.c_double), _ptr(ex.fixed, C.c_int), _ptr(F, C.c_double),
                          _ptr(J, C.c_double))
        return (F[:M], J[:M].copy()) if jac else F[:M]

    # -- batched LM ---------------------------------------------------------
    def solve(self, X0, s, ex: Optional[Extra] = None, maxit=300, tol=1e-12, stall_every=40,
              stall_ratio=0.7, xmax=1e3, mu0=1e-3, nthreads=None):
        ex = ex or Extra(s)
        X0 = np.ascontiguousarray(np.atleast_2d(X0), dtype=np.float64)
        N, n = X0.shape
        assert n == nvars(s)
        X = np.zeros_like(X0)
        mf, cost = np.full(N, np.inf), np.full(N, np.inf)
        it, st = np.zeros(N, dtype=np.int32), np.zeros(N, dtype=np.int32)
        rl = ex.rhs_for(N)
        _dll.pep_solve(C.c_int(self.h), C.c_int(s), C.c_longlong(N), _ptr(X0, C.c_double),
                       C.c_double(ex.wD1), C.c_int(ex.kap), _ptr(ex.wC, C.c_double), C.c_int(ex.nlin), _ptr(ex.K, C.c_double),
                       _ptr(rl, C.c_double), _ptr(ex.fixed, C.c_int), C.c_int(maxit), C.c_int(stall_every),
                       C.c_double(stall_ratio), C.c_double(tol), C.c_double(xmax), C.c_double(mu0),
                       C.c_int(nthreads or NTHREADS), _ptr(X, C.c_double), _ptr(mf, C.c_double),
                       _ptr(cost, C.c_double), _ptr(it, C.c_int), _ptr(st, C.c_int))
        return X, mf, cost, it, st

    def random(self, s, nstart, seed=0, sigA=1.0, sigB=0.3, cspread=1.0, cs1=0, sorted_c=0,
               ex: Optional[Extra] = None, maxit=300, tol=1e-12, stall_every=40, stall_ratio=0.7,
               xmax=1e3, mu0=1e-3, nthreads=None, cap=20000):
        ex = ex or Extra(s)
        n = nvars(s)
        X = np.zeros((cap, n))
        mf, cost = np.zeros(cap), np.zeros(cap)
        ids = np.zeros(cap, dtype=np.int64)
        it, st = np.zeros(cap, dtype=np.int32), np.zeros(cap, dtype=np.int32)
        stats = np.zeros(2, dtype=np.int64)
        rl = None
        if ex.nlin:
            rl = np.ascontiguousarray(ex.rhs if ex.rhs is not None else np.zeros(ex.nlin))
        k = _dll.pep_random(
            C.c_int(self.h), C.c_int(s), C.c_longlong(nstart), C.c_uint64(seed), C.c_double(sigA),
            C.c_double(sigB), C.c_double(cspread), C.c_int(cs1), C.c_int(sorted_c), C.c_double(ex.wD1), C.c_int(ex.kap),
            _ptr(ex.wC, C.c_double), C.c_int(ex.nlin), _ptr(ex.K, C.c_double), _ptr(rl, C.c_double),
            _ptr(ex.fixed, C.c_int), C.c_int(maxit), C.c_int(stall_every), C.c_double(stall_ratio),
            C.c_double(tol), C.c_double(xmax), C.c_double(mu0), C.c_int(nthreads or NTHREADS),
            C.c_longlong(cap), _ptr(X, C.c_double), _ptr(mf, C.c_double), _ptr(cost, C.c_double),
            _ptr(ids, C.c_longlong), _ptr(it, C.c_int), _ptr(st, C.c_int), _ptr(stats, C.c_longlong))
        return X[:k].copy(), dict(nconv=int(stats[0]), iters=int(stats[1]), maxF=mf[:k].copy(), it=it[:k].copy())

    def polish_quad(self, x, s, ex: Optional[Extra] = None, maxit=40, tol=1e-31, floor=1e-46):
        ex = ex or Extra(s)
        hi = np.array(x, dtype=np.float64)
        lo = np.zeros_like(hi)
        hist = np.zeros(maxit)
        rl = ex.rhs_for(1)
        k = _dll.pep_polish_quad(C.c_int(self.h), C.c_int(s), _ptr(hi, C.c_double), _ptr(lo, C.c_double),
                                 C.c_double(ex.wD1), C.c_int(ex.kap), _ptr(ex.wC, C.c_double), C.c_int(ex.nlin),
                                 _ptr(ex.K, C.c_double), _ptr(rl, C.c_double), _ptr(ex.fixed, C.c_int),
                                 C.c_int(maxit), C.c_double(tol), C.c_double(floor), _ptr(hist, C.c_double))
        return hi, lo, hist[: min(k + 1, maxit)]


def rank_info(J: np.ndarray, rtol=1e-9):
    sv = np.linalg.svd(J, compute_uv=False)
    r = int((sv > rtol * sv[0]).sum())
    return r, sv


def load_baseline(name: str) -> Tuple[np.ndarray, int, dict]:
    doc = json.loads((ROOT / "benchmarks" / "baselines.json").read_text(encoding="utf-8"))
    m = doc["methods"][name]
    f = lambda v: float(Fraction(v)) if "/" in v else float(v)
    A = [[f(v) for v in row] for row in m["A"]]
    b = [f(v) for v in m["b"]]
    return pack(A, b), m["s"], m

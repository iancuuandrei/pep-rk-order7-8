r"""
Massively Parallel Batched Float64 Levenberg-Marquardt GPU Solver for PEP(s, p, q) RK Methods.

Runs B = 256..4096 trajectories simultaneously on NVIDIA RTX 5050 (Blackwell sm_120):
  - 6 mathematically diverse initial seed families:
      1. gauss_small / gauss_med (scaled random tableaux)
      2. quad_lobatto / quad_cheb (Gauss-Lobatto & Chebyshev quadrature-initialized)
      3. c2_biased (Butcher C(1)+C(2) simplifying assumption seeds)
      4. c2_d1_joint (joint C(1)+C(2)+D(1) simplifying assumption seeds)
      5. lifted_pep (stage-lifted published & previously discovered PEP methods)
  - Two-phase optimization schedule with EXACT analytical Jacobians:
      * Phase 1: Soft cleanliness (||A||_F + box hinge) & imaginary-axis stability
        (leading d_{m0} < 0 + smooth log-barrier on |R(iy_k)|^2 <= 1) across 4 penalty profiles.
      * Phase 2: Pure exact Levenberg-Marquardt (zero penalties!) with Marquardt diagonal
        scaling, Nielsen trust-region damping, and dynamic active-batch compaction.
      * Phase 2b: Extra high-precision polish burst on promising near-converged trajectories.
      * Optional Phase 3: Nullspace / manifold continuation from converged solutions to
        boost I_stab/s and shrink max_coeff!
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch

ARENA_ROOT = Path(__file__).resolve().parent.parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.polisher import pack_tableau, unpack_tableau
from referee.published_methods import PUBLISHED_METHODS
from solvers.cuda_pep.gpu_evaluator import GPUBSeriesEvaluator, compute_i_stab_from_alphas_np


# ---------------------------------------------------------------------------
# Quadrature & Simplifying Assumption Seed Generators (CPU vectorized -> GPU)
# ---------------------------------------------------------------------------

def _gauss_lobatto_nodes_01(s: int) -> np.ndarray:
    """s Gauss-Lobatto nodes mapped to [0, 1] with c[0]=0, c[-1]=1."""
    if s <= 2:
        return np.linspace(0.0, 1.0, s)
    # Interior nodes are roots of P'_{s-1}(x) on [-1, 1]
    coeffs = np.zeros(s)
    coeffs[-1] = 1.0
    p_der = np.polynomial.legendre.legder(coeffs)
    interior = np.sort(np.polynomial.legendre.legroots(p_der).real)
    nodes = np.concatenate(([-1.0], interior, [1.0]))
    return 0.5 * (nodes + 1.0)


def _chebyshev_lobatto_nodes_01(s: int) -> np.ndarray:
    k = np.arange(s, dtype=np.float64)
    return 0.5 * (1.0 - np.cos(math.pi * k / max(s - 1, 1)))


def _solve_quadrature_b(
    c: np.ndarray, order: int, zero_b1: bool = False, ridge: float = 1e-6
) -> np.ndarray:
    """Solve sum_i b_i c_i^(k-1) = 1/k for k=1..order via regularized least squares."""
    s = len(c)
    k_ord = min(order, s - (1 if zero_b1 else 0))
    V = np.vander(c, N=k_ord, increasing=True).T  # (k_ord, s)
    rhs = np.array([1.0 / k for k in range(1, k_ord + 1)], dtype=np.float64)
    if zero_b1 and s > 2:
        cols = [i for i in range(s) if i != 1]
        Vc = V[:, cols]
        # Regularized min-norm around 1/(s-1)
        b0 = np.full(len(cols), 1.0 / len(cols), dtype=np.float64)
        A_sys = Vc @ Vc.T + ridge * np.eye(k_ord)
        lam = np.linalg.solve(A_sys, rhs - Vc @ b0)
        bc = b0 + Vc.T @ lam
        b = np.zeros(s, dtype=np.float64)
        b[cols] = bc
    else:
        b0 = np.full(s, 1.0 / s, dtype=np.float64)
        A_sys = V @ V.T + ridge * np.eye(k_ord)
        lam = np.linalg.solve(A_sys, rhs - V @ b0)
        b = b0 + V.T @ lam
    # Normalize sum(b) = 1 cleanly
    sb = float(np.sum(b))
    if abs(sb) > 1e-6:
        b = b / sb
    return b


def _make_c1_row_A(c: np.ndarray, rng: np.random.Generator, noise_scale: float) -> np.ndarray:
    s = len(c)
    A = np.zeros((s, s), dtype=np.float64)
    for i in range(1, s):
        base = np.full(i, c[i] / float(i), dtype=np.float64)
        if i > 1:
            n = rng.normal(0.0, noise_scale / math.sqrt(i), size=i)
            n -= np.mean(n)
            A[i, :i] = base + n
        else:
            A[i, 0] = c[1]
    return A


def _make_c2_biased_A(
    c: np.ndarray, rng: np.random.Generator, noise_scale: float
) -> np.ndarray:
    """
    Build strictly lower A satisfying C(1): sum_{j<i} A_ij = c_i
    and C(2): sum_{j<i} A_ij c_j = c_i^2 / 2 for i >= 2, plus nullspace noise.
    """
    s = len(c)
    A = np.zeros((s, s), dtype=np.float64)
    A[1, 0] = c[1]
    for i in range(2, s):
        M = np.vstack([np.ones(i), c[:i]])  # (2, i)
        rhs = np.array([c[i], 0.5 * c[i] * c[i]], dtype=np.float64)
        # Minimum-norm solution via damped pseudoinverse
        MMT = M @ M.T + 1e-8 * np.eye(2)
        a_min = M.T @ np.linalg.solve(MMT, rhs)
        if i > 2:
            # Project Gaussian noise onto ker(M)
            z = rng.normal(0.0, noise_scale / math.sqrt(i), size=i)
            z_proj = z - M.T @ np.linalg.solve(MMT, M @ z)
            a_row = a_min + z_proj
        else:
            a_row = a_min
        A[i, :i] = np.clip(a_row, -4.0, 4.0)
    return A


def _make_c2_d1_joint_A(
    c: np.ndarray,
    b: np.ndarray,
    rng: np.random.Generator,
    c2_weight: float,
    d1_weight: float,
    noise_scale: float,
) -> np.ndarray:
    """
    Build strictly lower A solving joint linear system for C(1), C(2) (i>=2), and D(1) (j<s-1)
    via regularized SVD, plus perturbation in the small-singular-value subspace.
    """
    s = len(c)
    n_A = s * (s - 1) // 2
    idx_map = {}
    k = 0
    for i in range(1, s):
        for j in range(i):
            idx_map[(i, j)] = k
            k += 1

    rows = []
    rhs = []

    # C(1): sum_{j<i} A_ij = c_i for i = 1..s-1
    for i in range(1, s):
        r = np.zeros(n_A, dtype=np.float64)
        for j in range(i):
            r[idx_map[(i, j)]] = 1.0
        rows.append(r)
        rhs.append(c[i])

    # C(2): sum_{j<i} A_ij c_j = c_i^2 / 2 for i = 2..s-1
    if c2_weight > 0.0:
        for i in range(2, s):
            r = np.zeros(n_A, dtype=np.float64)
            for j in range(i):
                r[idx_map[(i, j)]] = c2_weight * c[j]
            rows.append(r)
            rhs.append(c2_weight * 0.5 * c[i] * c[i])

    # D(1): sum_{i>j} b_i A_ij = b_j (1 - c_j) for j = 0..s-2
    if d1_weight > 0.0:
        for j in range(s - 1):
            r = np.zeros(n_A, dtype=np.float64)
            for i in range(j + 1, s):
                r[idx_map[(i, j)]] = d1_weight * b[i]
            rows.append(r)
            rhs.append(d1_weight * b[j] * (1.0 - c[j]))

    M = np.asarray(rows, dtype=np.float64)
    y = np.asarray(rhs, dtype=np.float64)

    # Regularized least squares (Tikhonov) + near-nullspace perturbation
    U, S, Vt = np.linalg.svd(M, full_matrices=True)
    reg = 1e-2
    S_inv = S / (S * S + reg * reg)
    a_base = (Vt[: len(S)].T * S_inv) @ (U.T @ y)

    # Nullspace / weak-direction perturbation
    z = rng.normal(0.0, noise_scale / math.sqrt(s), size=n_A)
    weights = np.ones(n_A, dtype=np.float64)
    weights[: len(S)] = 1.0 / (1.0 + (S / 0.15) ** 2)
    a_vec = a_base + Vt.T @ (weights * z)
    a_vec = np.clip(a_vec, -3.5, 3.5)

    A = np.zeros((s, s), dtype=np.float64)
    for (i, j), idx in idx_map.items():
        A[i, j] = a_vec[idx]
    return A


def _lift_tableau(
    A0: np.ndarray,
    b0: np.ndarray,
    target_s: int,
    rng: np.random.Generator,
    noise_scale: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Lift an s0-stage explicit RK tableau into target_s >= s0 stages with perturbation."""
    s0 = len(b0)
    if s0 == target_s:
        A = A0.copy()
        b = b0.copy()
    elif s0 < target_s:
        mode = int(rng.integers(0, 2))
        if mode == 0:
            # Append stages at end
            A = np.zeros((target_s, target_s), dtype=np.float64)
            A[:s0, :s0] = A0
            b = np.zeros(target_s, dtype=np.float64)
            b[:s0] = b0
            for i in range(s0, target_s):
                ci = float(rng.uniform(0.1, 1.05))
                row = rng.normal(ci / i, 0.25 / math.sqrt(i), size=i)
                row += (ci - np.sum(row)) / i
                A[i, :i] = row
                b[i] = float(rng.normal(0.0, 0.08))
            b /= max(abs(float(np.sum(b))), 1e-6)
        else:
            # Split random existing stages (preserves exact B-series before noise!)
            A = A0.copy()
            b = b0.copy()
            while len(b) < target_s:
                cur_s = len(b)
                k = int(rng.integers(1, cur_s))
                new_A = np.zeros((cur_s + 1, cur_s + 1), dtype=np.float64)
                # Copy rows/cols splitting stage k into k and k+1
                for i in range(cur_s + 1):
                    src_i = i if i <= k else i - 1
                    for j in range(i):
                        if j < k:
                            new_A[i, j] = A[src_i, j]
                        elif j == k:
                            if i == k + 1:
                                new_A[i, j] = 0.0
                            else:
                                new_A[i, j] = 0.5 * A[src_i, k]
                        elif j == k + 1:
                            new_A[i, j] = 0.5 * A[src_i, k]
                        else:
                            new_A[i, j] = A[src_i, j - 1]
                new_b = np.zeros(cur_s + 1, dtype=np.float64)
                new_b[:k] = b[:k]
                new_b[k] = 0.5 * b[k]
                new_b[k + 1] = 0.5 * b[k]
                new_b[k + 2 :] = b[k + 1 :]
                A, b = new_A, new_b
    else:
        # Truncate if s0 > target_s (unlikely)
        A = A0[:target_s, :target_s].copy()
        b = b0[:target_s].copy()

    # Add strictly lower perturbation
    mask = np.tril(np.ones((target_s, target_s), dtype=np.float64), k=-1)
    A = A + mask * rng.normal(0.0, noise_scale, size=(target_s, target_s))
    b = b + rng.normal(0.0, noise_scale * 0.5, size=target_s)
    sb = float(np.sum(b))
    if abs(sb) > 1e-4:
        b = b / sb
    return A, b


def generate_diverse_seeds(
    s: int,
    p: int,
    q: int,
    batch_size: int,
    rng_seed: int = 12345,
    warm_pool: Optional[Sequence[Tuple[np.ndarray, np.ndarray]]] = None,
) -> Tuple[np.ndarray, List[str]]:
    """
    Generate batch_size diverse initial tableaux packed as (B, n_vars) float64
    plus per-trajectory seed_family tags.
    """
    rng = np.random.default_rng(rng_seed)
    n_vars = s * (s + 1) // 2
    xs = np.zeros((batch_size, n_vars), dtype=np.float64)
    families: List[str] = []

    # Build library of liftable reference methods (strictly <= s stages, clean ones)
    lift_lib: List[Tuple[np.ndarray, np.ndarray]] = []
    for name in ["PEP(5,2,6)", "PEP(6,3,6)", "PEP(7,4,6)"]:
        m = PUBLISHED_METHODS[name]
        if m["s"] <= s:
            A0 = np.array([[float(v) for v in row] for row in m["A"]], dtype=np.float64)
            b0 = np.array([float(v) for v in m["b"]], dtype=np.float64)
            lift_lib.append((A0, b0))
    if warm_pool:
        for A0, b0 in warm_pool:
            if len(b0) <= s:
                lift_lib.append((np.asarray(A0, dtype=np.float64), np.asarray(b0, dtype=np.float64)))

    # Proportions across 8 mathematically diverse seed families
    n_lift = int(batch_size * (0.12 if warm_pool else 0.06)) if lift_lib else 0
    n_g_small = int(batch_size * 0.10)
    n_g_med = int(batch_size * 0.10)
    n_g_wide = int(batch_size * 0.10)
    n_quad = int(batch_size * 0.14)
    n_sym = int(batch_size * 0.14)
    n_c2 = int(batch_size * 0.16)
    n_c2d1 = batch_size - (n_lift + n_g_small + n_g_med + n_g_wide + n_quad + n_sym + n_c2)

    idx = 0

    # 1. Scaled Gaussian small
    for _ in range(n_g_small):
        A = np.tril(rng.normal(0.0, 0.45 / math.sqrt(s), size=(s, s)), k=-1)
        b = rng.normal(1.0 / s, 0.35 / s, size=s)
        b /= max(abs(float(np.sum(b))), 1e-4)
        xs[idx] = pack_tableau(A, b)
        families.append("gauss_small")
        idx += 1

    # 2. Scaled Gaussian medium
    for _ in range(n_g_med):
        A = np.tril(rng.normal(0.0, 0.95 / math.sqrt(s), size=(s, s)), k=-1)
        b = rng.normal(1.0 / s, 0.85 / s, size=s)
        b /= max(abs(float(np.sum(b))), 1e-4)
        xs[idx] = pack_tableau(A, b)
        families.append("gauss_med")
        idx += 1

    # 2b. Wide Gaussian (explores negative-b / larger-A basins like PEP(6,3,6) & PEP(7,5,6))
    for _ in range(n_g_wide):
        A = np.tril(rng.normal(0.0, 1.55 / math.sqrt(s), size=(s, s)), k=-1)
        b = rng.normal(1.0 / s, 1.6 / s, size=s)
        b /= max(abs(float(np.sum(b))), 1e-4)
        xs[idx] = pack_tableau(A, b)
        families.append("gauss_wide")
        idx += 1

    # 3. Gauss-Lobatto / Chebyshev quadrature seeds
    gl_base = _gauss_lobatto_nodes_01(s)
    ch_base = _chebyshev_lobatto_nodes_01(s)
    for k in range(n_quad):
        if k % 2 == 0:
            c = gl_base + rng.normal(0.0, 0.04, size=s)
            tag = "quad_lobatto"
        else:
            c = ch_base + rng.normal(0.0, 0.05, size=s)
            tag = "quad_cheb"
        c[0] = 0.0
        if k % 4 == 0:
            c[-1] = 1.0
        b = _solve_quadrature_b(c, order=min(s, q), zero_b1=False, ridge=1e-4)
        A = _make_c1_row_A(c, rng, noise_scale=float(rng.uniform(0.15, 0.7)))
        xs[idx] = pack_tableau(A, b)
        families.append(tag)
        idx += 1

    # 3b. Symmetric / Palindromic quadrature seeds (c_i = 1 - c_{s-1-i}, b_i = b_{s-1-i})
    # Automatically satisfies odd-order quadrature + strongly favors high I_stab & small maxC!
    for k in range(n_sym):
        half_n = s // 2
        if k % 2 == 0:
            c_left = gl_base[:half_n] + rng.normal(0.0, 0.03, size=half_n)
        else:
            c_left = np.sort(rng.uniform(0.0, 0.49, size=half_n))
        c_left[0] = 0.0
        if s % 2 == 1:
            c = np.concatenate([c_left, [0.5], 1.0 - c_left[::-1]])
        else:
            c = np.concatenate([c_left, 1.0 - c_left[::-1]])
        b = _solve_quadrature_b(c, order=min(s, q), zero_b1=False, ridge=1e-4)
        b = 0.5 * (b + b[::-1])
        b /= max(abs(float(np.sum(b))), 1e-6)
        A = _make_c2_d1_joint_A(
            c, b, rng, c2_weight=0.8, d1_weight=1.0, noise_scale=float(rng.uniform(0.12, 0.65))
        )
        xs[idx] = pack_tableau(A, b)
        families.append("sym_palin")
        idx += 1

    # 4. C(2)-biased seeds
    for k in range(n_c2):
        if k % 3 == 0:
            c = gl_base + rng.normal(0.0, 0.05, size=s)
        elif k % 3 == 1:
            c = ch_base + rng.normal(0.0, 0.06, size=s)
        else:
            c = np.sort(rng.uniform(0.0, 1.0, size=s))
        c[0] = 0.0
        c[1] = float(rng.uniform(0.03, 0.25))
        zero_b1 = (k % 2 == 0)
        b = _solve_quadrature_b(c, order=min(s - 1, p + 2), zero_b1=zero_b1, ridge=1e-4)
        A = _make_c2_biased_A(c, rng, noise_scale=float(rng.uniform(0.15, 0.8)))
        xs[idx] = pack_tableau(A, b)
        families.append("c2_biased")
        idx += 1

    # 5. Joint C(2) + D(1) (and pure D(1)) seeds
    for k in range(n_c2d1):
        if k % 3 == 0:
            c = gl_base + rng.normal(0.0, 0.04, size=s)
        elif k % 3 == 1:
            c = ch_base + rng.normal(0.0, 0.05, size=s)
        else:
            c = np.sort(rng.uniform(-0.05, 1.05, size=s))
        c[0] = 0.0
        c[-1] = 1.0
        zero_b1 = (k % 3 == 0)
        b = _solve_quadrature_b(c, order=min(s - 1, p + 2), zero_b1=zero_b1, ridge=1e-3)
        c2_w = 1.0 if (k % 2 == 0) else 0.15
        d1_w = 1.0
        A = _make_c2_d1_joint_A(
            c, b, rng, c2_weight=c2_w, d1_weight=d1_w, noise_scale=float(rng.uniform(0.15, 0.85))
        )
        xs[idx] = pack_tableau(A, b)
        families.append("c2_d1_joint" if c2_w > 0.5 else "d1_biased")
        idx += 1

    # 6. Lifted PEP seeds
    for k in range(n_lift):
        A0, b0 = lift_lib[k % len(lift_lib)]
        ns = float(rng.uniform(0.03, 0.25))
        A, b = _lift_tableau(A0, b0, s, rng, noise_scale=ns)
        xs[idx] = pack_tableau(A, b)
        families.append("lifted_pep")
        idx += 1

    return xs, families


# ---------------------------------------------------------------------------
# Batched GPU Levenberg-Marquardt Engine
# ---------------------------------------------------------------------------

def _assign_penalty_profiles(
    B: int, device: torch.device
) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, List[str]]:
    """
    Assign each trajectory in the batch one of 4 Phase-1 regularization profiles:
      0: pure_exact          (25%) - tiny overflow guard only
      1: clean_mild          (25%) - gentle ||A||_F, box <= 4.0, mild I_stab push
      2: clean_stable_strong (35%) - strong cleanliness box <= 2.5 + strong I_stab push
      3: ultra_stable        (15%) - aggressive I_stab push up to 0.55*s
    """
    w_A = np.zeros(B, dtype=np.float64)
    w_box = np.zeros(B, dtype=np.float64)
    c_box = np.zeros(B, dtype=np.float64)
    w_stab = np.zeros(B, dtype=np.float64)
    names: List[str] = []

    for i in range(B):
        r = i % 20
        if r < 5:
            # pure_exact
            w_A[i] = 0.0
            w_box[i] = 1e-3
            c_box[i] = 18.0
            w_stab[i] = 0.0
            names.append("pure")
        elif r < 10:
            # clean_mild
            w_A[i] = 0.015
            w_box[i] = 0.08
            c_box[i] = 4.0
            w_stab[i] = 0.25
            names.append("clean_mild")
        elif r < 17:
            # clean_stable_strong
            w_A[i] = 0.04
            w_box[i] = 0.20
            c_box[i] = 2.5
            w_stab[i] = 1.0
            names.append("clean_stab")
        else:
            # ultra_stable
            w_A[i] = 0.01
            w_box[i] = 0.05
            c_box[i] = 6.0
            w_stab[i] = 2.5
            names.append("ultra_stab")

    return (
        torch.tensor(w_A, dtype=torch.float64, device=device),
        torch.tensor(w_box, dtype=torch.float64, device=device),
        torch.tensor(c_box, dtype=torch.float64, device=device),
        torch.tensor(w_stab, dtype=torch.float64, device=device),
        names,
    )


class BatchedGPULMSolver:
    """
    Two-phase batched float64 Levenberg-Marquardt solver on RTX 5050
    with exact B-series Jacobian row equilibration (collapses 150,000x order-1..8
    scale spread down to O(1) so order-7 and order-8 equations converge to ~1e-15!).
    """

    def __init__(self, s: int, p: int, q: int, device: str = "cuda") -> None:
        self.s = s
        self.p = p
        self.q = q
        self.device = torch.device(device)
        self.ev = GPUBSeriesEvaluator(s, p, q, device=device)

        # Calibrate exact constant row-equilibration weights w_eq (m_eq,)
        # so every classical & PEP row (orders 1..q) has median ||J_i||_2 ~ O(1)!
        xs_cal, _ = generate_diverse_seeds(s, p, q, batch_size=32, rng_seed=7777 + s * 13 + q)
        x_cal_t = torch.tensor(xs_cal, dtype=torch.float64, device=self.device)
        with torch.no_grad():
            _, J_cal = self.ev.eval_residual_and_jacobian(x_cal_t)
            row_med = torch.linalg.norm(J_cal, dim=2).median(dim=0).values
            # Normalize relative to order-1 row norm, clamp gently to [1.0, 2e4]
            ref_norm = row_med[0].clamp(min=1.0)
            w_eq = (ref_norm / row_med.clamp(min=1e-6)).clamp(min=1.0, max=2e4)
        self.row_w = w_eq  # (m_eq,)
        self.row_w_col = w_eq.view(1, -1, 1)  # (1, m_eq, 1)

        # Imaginary-axis stability grid points y_k = eta_k * s
        etas = torch.tensor([0.16, 0.26, 0.36, 0.46], dtype=torch.float64, device=self.device)
        ys = etas * float(s)  # (4,)
        powers = torch.arange(1, s + 1, dtype=torch.float64, device=self.device) * 2.0
        # y_pows[k, m] = y_k^(2*(m+1)) -> shape (4, s)
        self.y_pows = ys.unsqueeze(1) ** powers.unsqueeze(0)

        # Leading imaginary stability index m0 (0-indexed into d[:, m])
        self.m0_idx = (q // 2)  # m0 = q//2 + 1 -> 0-indexed is q//2
        # Normalize d_{m0} to O(1) using (2*m0)! / 10
        self.d_lead_scale = math.factorial(2 * (self.m0_idx + 1)) / 10.0

    @torch.no_grad()
    def _eval_phase1_cost_only(
        self,
        x: torch.Tensor,
        w_A: torch.Tensor,
        w_box: torch.Tensor,
        c_box: torch.Tensor,
        w_stab: torch.Tensor,
    ) -> torch.Tensor:
        """Compute total Phase-1 equilibrated least-squares cost 0.5 * (||w_eq*r||^2 + penalties)."""
        r = self.ev.eval_residual(x) * self.row_w.unsqueeze(0)
        cost = 0.5 * (r * r).sum(dim=1)

        # ||A||_F penalty
        xA = x[:, : self.ev.n_A]
        cost = cost + 0.5 * (w_A * w_A) * (xA * xA).sum(dim=1)

        # Soft box hinge penalty
        over = torch.relu(x.abs() - c_box.unsqueeze(1))
        cost = cost + 0.5 * (w_box * w_box) * (over * over).sum(dim=1)

        # Stability penalties
        if (w_stab > 0).any():
            _, d = self.ev.eval_stability_only(x)
            # Leading d_{m0} <= -0.05 / scale
            d_lead_norm = self.d_lead_scale * d[:, self.m0_idx]
            r_lead = w_stab * torch.relu(d_lead_norm + 0.05)
            # Imaginary grid |R(iy_k)|^2 - 1 <= 0 with smooth log1p barrier
            E_grid = d @ self.y_pows.T  # (B, 4)
            r_grid = w_stab.unsqueeze(1) * torch.log1p(torch.relu(E_grid + 1e-6))
            cost = cost + 0.5 * (r_lead * r_lead) + 0.5 * (r_grid * r_grid).sum(dim=1)

        return cost

    @torch.no_grad()
    def _eval_phase1_Hg_cost(
        self,
        x: torch.Tensor,
        w_A: torch.Tensor,
        w_box: torch.Tensor,
        c_box: torch.Tensor,
        w_stab: torch.Tensor,
    ) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """
        Compute exact Gauss-Newton normal equations (H, g, cost, res_max_exact) in Phase 1.
        H: (B, n, n), g: (B, n), cost: (B,), res_max_exact: (B,)
        """
        r_raw, J_raw = self.ev.eval_residual_and_jacobian(x)
        res_max = r_raw.abs().max(dim=1).values
        r = r_raw * self.row_w.unsqueeze(0)
        J = J_raw * self.row_w_col
        cost = 0.5 * (r * r).sum(dim=1)

        JT = J.transpose(1, 2)
        H = torch.bmm(JT, J)
        g = torch.bmm(JT, r.unsqueeze(-1)).squeeze(-1)

        # Frobenius A penalty (pure diagonal addition to H!)
        wA2 = w_A * w_A
        n_A = self.ev.n_A
        H[:, :n_A, :n_A].diagonal(dim1=1, dim2=2).add_(wA2.unsqueeze(1))
        g[:, :n_A].add_(wA2.unsqueeze(1) * x[:, :n_A])
        cost = cost + 0.5 * wA2 * (x[:, :n_A] ** 2).sum(dim=1)

        # Soft box hinge penalty (pure diagonal addition to H!)
        abs_x = x.abs()
        c_exp = c_box.unsqueeze(1)
        active_box = (abs_x > c_exp).to(torch.float64)
        over = torch.sign(x) * torch.relu(abs_x - c_exp)
        wb2 = w_box * w_box
        H.diagonal(dim1=1, dim2=2).add_(wb2.unsqueeze(1) * active_box)
        g.add_(wb2.unsqueeze(1) * over)
        cost = cost + 0.5 * wb2 * (over * over).sum(dim=1)

        # Imaginary-axis stability penalty (5 analytical Jacobian rows!)
        if (w_stab > 0).any():
            _, d, _, dd = self.ev.eval_stability_and_jacobian(x)

            # 1) Leading coefficient d_{m0}
            d_lead_norm = self.d_lead_scale * d[:, self.m0_idx]
            act_lead = (d_lead_norm + 0.05 > 0.0).to(torch.float64)
            r_lead = w_stab * torch.relu(d_lead_norm + 0.05)  # (B,)
            J_lead = (w_stab * act_lead * self.d_lead_scale).unsqueeze(1) * dd[:, self.m0_idx, :]  # (B, n)

            # 2) Imaginary grid E_k = sum_m d_m y_k^{2m}
            E_grid = d @ self.y_pows.T  # (B, 4)
            dE_grid = torch.matmul(self.y_pows.unsqueeze(0), dd)  # (B, 4, n)
            u_grid = torch.relu(E_grid + 1e-6)
            act_grid = (E_grid + 1e-6 > 0.0).to(torch.float64)
            r_grid = w_stab.unsqueeze(1) * torch.log1p(u_grid)  # (B, 4)
            # d/dx [w * log(1 + u)] = w * act / (1 + u) * dE
            scale_grid = (w_stab.unsqueeze(1) * act_grid) / (1.0 + u_grid)  # (B, 4)
            J_grid = scale_grid.unsqueeze(-1) * dE_grid  # (B, 4, n)

            r_st = torch.cat([r_lead.unsqueeze(1), r_grid], dim=1)  # (B, 5)
            J_st = torch.cat([J_lead.unsqueeze(1), J_grid], dim=1)  # (B, 5, n)

            H = H + torch.bmm(J_st.transpose(1, 2), J_st)
            g = g + torch.bmm(J_st.transpose(1, 2), r_st.unsqueeze(-1)).squeeze(-1)
            cost = cost + 0.5 * (r_st * r_st).sum(dim=1)

        return H, g, cost, res_max

    @torch.no_grad()
    def _lm_step_solve(
        self,
        H: torch.Tensor,
        g: torch.Tensor,
        mu: torch.Tensor,
        max_step: float,
    ) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Solve (H + mu * D) dx = -g using batched float64 Cholesky with Marquardt scaling.
        Returns (dx, pred_red) where pred_red = 0.5 * dx^T (mu * D * dx - g).
        """
        B, n, _ = H.shape
        diag_H = H.diagonal(dim1=1, dim2=2).clamp(min=1e-6)
        # Blended Marquardt + identity scaling for robustness
        D = 0.7 * diag_H + 0.3 * torch.ones_like(diag_H)
        reg = mu.unsqueeze(1) * D + 1e-14

        H_reg = H.clone()
        H_reg.diagonal(dim1=1, dim2=2).add_(reg)

        L, info = torch.linalg.cholesky_ex(H_reg)

        # Fallback for any rare ill-conditioned matrix where Cholesky failed
        bad = info != 0
        if bad.any():
            H_bad = H[bad].clone()
            d_bad = H_bad.diagonal(dim1=1, dim2=2).abs().mean(dim=1, keepdim=True).clamp(min=1.0)
            H_bad.diagonal(dim1=1, dim2=2).add_(1e-3 * d_bad + 1e-4)
            L_bad, info_bad = torch.linalg.cholesky_ex(H_bad)
            # Final safeguard if still bad (e.g. NaN in H)
            still_bad = info_bad != 0
            if still_bad.any():
                eye = torch.eye(n, dtype=torch.float64, device=H.device).unsqueeze(0)
                L_bad[still_bad] = eye
            L[bad] = L_bad

        dx = torch.cholesky_solve(-g.unsqueeze(-1), L).squeeze(-1)
        # Zero out non-finite steps
        finite_dx = torch.isfinite(dx).all(dim=1)
        if not finite_dx.all():
            dx[~finite_dx] = 0.0

        # Smooth infinity-norm trust-region cap
        dx_max = dx.abs().max(dim=1).values
        scale = torch.clamp(max_step / dx_max.clamp(min=1e-30), max=1.0)
        dx = dx * scale.unsqueeze(1)

        # Predicted reduction: 0.5 * dx^T (reg * dx - g) (always > 0 for descent step)
        pred_red = 0.5 * (dx * (reg * dx - g)).sum(dim=1).clamp(min=1e-30)
        return dx, pred_red

    @torch.no_grad()
    def _qr_lm_step_solve(
        self,
        J: torch.Tensor,
        r: torch.Tensor,
        mu: torch.Tensor,
        max_step: float,
        chunk_size: int = 96,
    ) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        High-accuracy un-squared QR Levenberg-Marquardt step:
          min_dx || [J; sqrt(mu) * diag(s)] dx + [r; 0] ||_2
        Avoids squaring kappa(J) -> drives res_max cleanly down to ~1e-15!
        """
        B, m, n = J.shape
        dx_out = torch.empty((B, n), dtype=torch.float64, device=J.device)
        pred_out = torch.empty((B,), dtype=torch.float64, device=J.device)
        eye_n = torch.eye(n, dtype=torch.float64, device=J.device).unsqueeze(0)

        for b0 in range(0, B, chunk_size):
            b1 = min(b0 + chunk_size, B)
            Jc = J[b0:b1]
            rc = r[b0:b1]
            muc = mu[b0:b1]
            bc = b1 - b0

            # Column norm scaling (sqrt of diag(J^T J))
            col_norm = torch.linalg.norm(Jc, dim=1).clamp(min=1e-4)  # (bc, n)
            d_scale = torch.sqrt(muc.clamp(min=1e-28)).unsqueeze(1) * (0.7 * col_norm + 0.3)
            D_mat = eye_n * d_scale.unsqueeze(2)  # (bc, n, n)
            Aug = torch.cat([Jc, D_mat], dim=1)  # (bc, m+n, n)
            rhs = torch.cat([-rc, torch.zeros((bc, n), dtype=torch.float64, device=J.device)], dim=1)

            Q, R = torch.linalg.qr(Aug, mode="reduced")  # Q: (bc, m+n, n), R: (bc, n, n)
            QTb = torch.bmm(Q.transpose(1, 2), rhs.unsqueeze(-1))  # (bc, n, 1)
            # Stabilize tiny R diagonals if any exact rank deficiency
            r_diag = R.diagonal(dim1=1, dim2=2)
            tiny = r_diag.abs() < 1e-15
            if tiny.any():
                R = R.clone()
                R.diagonal(dim1=1, dim2=2).copy_(torch.where(tiny, torch.full_like(r_diag, 1e-15), r_diag))
            dxc = torch.linalg.solve_triangular(R, QTb, upper=True).squeeze(-1)

            fin = torch.isfinite(dxc).all(dim=1)
            if not fin.all():
                dxc[~fin] = 0.0

            dx_max = dxc.abs().max(dim=1).values
            sc = torch.clamp(max_step / dx_max.clamp(min=1e-30), max=1.0)
            dxc = dxc * sc.unsqueeze(1)

            # Predicted reduction = 0.5 * (||r||^2 - ||J dx + r||^2)
            r_lin = rc + torch.bmm(Jc, dxc.unsqueeze(-1)).squeeze(-1)
            pr = 0.5 * ((rc * rc).sum(dim=1) - (r_lin * r_lin).sum(dim=1)).clamp(min=1e-30)

            dx_out[b0:b1] = dxc
            pred_out[b0:b1] = pr

        return dx_out, pred_out

    @torch.no_grad()
    def solve_batch(
        self,
        x_init_np: np.ndarray,
        phase1_iters: int = 120,
        phase2_iters: int = 260,
        polish_iters: int = 140,
        tol_stop: float = 2e-14,
        use_phase1: bool = True,
        profile_override: Optional[str] = None,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """
        Run full two-phase batched LM optimization on x_init_np (B, n_vars).
        Returns final x, exact residuals, stability metrics, profiles, and timing stats.
        """
        t_start = time.perf_counter()
        B = x_init_np.shape[0]
        x = torch.tensor(x_init_np, dtype=torch.float64, device=self.device)

        w_A, w_box, c_box, w_stab, prof_names = _assign_penalty_profiles(B, self.device)
        if profile_override == "pure":
            w_A.zero_()
            w_box.fill_(1e-4)
            c_box.fill_(25.0)
            w_stab.zero_()
            prof_names = ["pure"] * B
        elif profile_override == "clean_stab":
            w_A.fill_(0.04)
            w_box.fill_(0.20)
            c_box.fill_(2.5)
            w_stab.fill_(1.2)
            prof_names = ["clean_stab"] * B
        elif profile_override == "ultra_stab":
            w_A.fill_(0.015)
            w_box.fill_(0.08)
            c_box.fill_(4.5)
            w_stab.fill_(3.0)
            prof_names = ["ultra_stab"] * B
        elif profile_override == "mixed_cont":
            half = B // 2
            w_A[:half] = 0.04
            w_box[:half] = 0.20
            c_box[:half] = 2.5
            w_stab[:half] = 1.2
            w_A[half:] = 0.015
            w_box[half:] = 0.08
            c_box[half:] = 4.5
            w_stab[half:] = 3.0
            prof_names = ["clean_stab"] * half + ["ultra_stab"] * (B - half)

        # --------------------- PHASE 1: Cleanliness + Stability Basin Search ---------------------
        if use_phase1 and phase1_iters > 0:
            mu = torch.full((B,), 1e-2, dtype=torch.float64, device=self.device)
            nu = torch.full((B,), 2.0, dtype=torch.float64, device=self.device)

            H, g, cost, _ = self._eval_phase1_Hg_cost(x, w_A, w_box, c_box, w_stab)
            # Track which trajectories need fresh H, g
            need_eval = torch.zeros(B, dtype=torch.bool, device=self.device)

            for it in range(phase1_iters):
                if it > 0 and need_eval.any():
                    # Re-evaluate H, g for accepted trajectories (or whole batch if >50% accepted)
                    if need_eval.float().mean().item() > 0.5:
                        H, g, cost, _ = self._eval_phase1_Hg_cost(x, w_A, w_box, c_box, w_stab)
                    else:
                        idx_e = torch.nonzero(need_eval, as_tuple=False).squeeze(-1)
                        He, ge, ce, _ = self._eval_phase1_Hg_cost(
                            x[idx_e], w_A[idx_e], w_box[idx_e], c_box[idx_e], w_stab[idx_e]
                        )
                        H[idx_e] = He
                        g[idx_e] = ge
                        cost[idx_e] = ce
                    need_eval.zero_()

                dx, pred_red = self._lm_step_solve(H, g, mu, max_step=1.8)
                x_try = x + dx
                # Reject exploding trials immediately
                valid_x = torch.isfinite(x_try).all(dim=1) & (x_try.abs().max(dim=1).values < 1e3)
                x_eval = torch.where(valid_x.unsqueeze(1), x_try, x)
                cost_try = self._eval_phase1_cost_only(x_eval, w_A, w_box, c_box, w_stab)

                act_red = cost - cost_try
                accept = valid_x & torch.isfinite(cost_try) & (act_red > 0.0)

                if accept.any():
                    x[accept] = x_try[accept]
                    cost[accept] = cost_try[accept]
                    need_eval[accept] = True
                    rho = (act_red[accept] / pred_red[accept]).clamp(0.0, 2.0)
                    fac = torch.clamp(1.0 - (2.0 * rho - 1.0) ** 3, min=1.0 / 3.0)
                    mu[accept] = (mu[accept] * fac).clamp(min=1e-12)
                    nu[accept] = 2.0

                rej = ~accept
                if rej.any():
                    mu[rej] = (mu[rej] * nu[rej]).clamp(max=1e8)
                    nu[rej] = (nu[rej] * 2.0).clamp(max=64.0)

        # --------------------- PHASE 2: Pure Exact Equilibrated LM with Active Compaction ---------------------
        # Zero penalties! Drive exact equilibrated B-series residual to machine precision!
        active_idx = torch.arange(B, device=self.device)
        x_act = x.clone()
        mu_act = torch.full((B,), 1e-3, dtype=torch.float64, device=self.device)
        nu_act = torch.full((B,), 2.0, dtype=torch.float64, device=self.device)
        stall_act = torch.zeros((B,), dtype=torch.int32, device=self.device)

        r_raw_act, J_raw_act = self.ev.eval_residual_and_jacobian(x_act)
        r_act = r_raw_act * self.row_w.unsqueeze(0)
        J_act = J_raw_act * self.row_w_col
        cost_act = 0.5 * (r_act * r_act).sum(dim=1)
        rmax_eq_act = r_act.abs().max(dim=1).values
        JT = J_act.transpose(1, 2)
        H_act = torch.bmm(JT, J_act)
        g_act = torch.bmm(JT, r_act.unsqueeze(-1)).squeeze(-1)
        need_jac = torch.zeros(B, dtype=torch.bool, device=self.device)

        # Global buffers to write back finished trajectories
        x_final = x.clone()
        rmax_eq_final = rmax_eq_act.clone()
        tol_eq_stop = max(tol_stop * 10.0, 1e-13)

        for it in range(phase2_iters):
            n_act = active_idx.numel()
            if n_act == 0:
                break

            if it > 0 and need_jac.any():
                frac = need_jac.float().mean().item()
                if frac > 0.5:
                    r_raw_act, J_raw_act = self.ev.eval_residual_and_jacobian(x_act)
                    r_act = r_raw_act * self.row_w.unsqueeze(0)
                    J_act = J_raw_act * self.row_w_col
                    cost_act = 0.5 * (r_act * r_act).sum(dim=1)
                    rmax_eq_act = r_act.abs().max(dim=1).values
                    JT = J_act.transpose(1, 2)
                    H_act = torch.bmm(JT, J_act)
                    g_act = torch.bmm(JT, r_act.unsqueeze(-1)).squeeze(-1)
                else:
                    ie = torch.nonzero(need_jac, as_tuple=False).squeeze(-1)
                    re_raw, Je_raw = self.ev.eval_residual_and_jacobian(x_act[ie])
                    re = re_raw * self.row_w.unsqueeze(0)
                    Je = Je_raw * self.row_w_col
                    cost_act[ie] = 0.5 * (re * re).sum(dim=1)
                    rmax_eq_act[ie] = re.abs().max(dim=1).values
                    JTe = Je.transpose(1, 2)
                    H_act[ie] = torch.bmm(JTe, Je)
                    g_act[ie] = torch.bmm(JTe, re.unsqueeze(-1)).squeeze(-1)
                need_jac.zero_()

            # Check convergence / divergence and compact if worthwhile
            done_conv = rmax_eq_act <= tol_eq_stop
            done_stall = (stall_act >= 40) | (~torch.isfinite(cost_act)) | (mu_act >= 1e10)
            done = done_conv | done_stall
            if done.any():
                x_final[active_idx[done]] = x_act[done]
                rmax_eq_final[active_idx[done]] = rmax_eq_act[done]
                keep = ~done
                if keep.sum().item() == 0:
                    active_idx = active_idx[keep]
                    break
                # Compact whenever >= 12% dropped or every 25 iters
                if (done.float().mean().item() >= 0.12) or (it % 25 == 0):
                    active_idx = active_idx[keep]
                    x_act = x_act[keep]
                    mu_act = mu_act[keep]
                    nu_act = nu_act[keep]
                    stall_act = stall_act[keep]
                    cost_act = cost_act[keep]
                    rmax_eq_act = rmax_eq_act[keep]
                    H_act = H_act[keep]
                    g_act = g_act[keep]
                    need_jac = need_jac[keep]

            dx, pred_red = self._lm_step_solve(H_act, g_act, mu_act, max_step=1.5)
            x_try = x_act + dx
            valid_x = torch.isfinite(x_try).all(dim=1) & (x_try.abs().max(dim=1).values < 5e3)
            x_eval = torch.where(valid_x.unsqueeze(1), x_try, x_act)
            r_try = self.ev.eval_residual(x_eval) * self.row_w.unsqueeze(0)
            cost_try = 0.5 * (r_try * r_try).sum(dim=1)
            rmax_try = r_try.abs().max(dim=1).values

            act_red = cost_act - cost_try
            accept = valid_x & torch.isfinite(cost_try) & (act_red > 0.0)

            # Secondary damped trial (0.35 * dx) for rejected steps that had moderate mu!
            retry_mask = (~accept) & (mu_act < 10.0) & (stall_act < 20)
            if retry_mask.any():
                ir = torch.nonzero(retry_mask, as_tuple=False).squeeze(-1)
                x_try2 = x_act[ir] + 0.35 * dx[ir]
                v2 = torch.isfinite(x_try2).all(dim=1) & (x_try2.abs().max(dim=1).values < 5e3)
                xe2 = torch.where(v2.unsqueeze(1), x_try2, x_act[ir])
                r_try2 = self.ev.eval_residual(xe2) * self.row_w.unsqueeze(0)
                c_try2 = 0.5 * (r_try2 * r_try2).sum(dim=1)
                rm2 = r_try2.abs().max(dim=1).values
                acc2 = v2 & torch.isfinite(c_try2) & (c_try2 < cost_act[ir])
                if acc2.any():
                    ir_acc = ir[acc2]
                    x_try[ir_acc] = x_try2[acc2]
                    cost_try[ir_acc] = c_try2[acc2]
                    rmax_try[ir_acc] = rm2[acc2]
                    act_red[ir_acc] = cost_act[ir_acc] - c_try2[acc2]
                    accept[ir_acc] = True

            if accept.any():
                x_act[accept] = x_try[accept]
                cost_act[accept] = cost_try[accept]
                rmax_eq_act[accept] = rmax_try[accept]
                need_jac[accept] = True
                rho = (act_red[accept] / pred_red[accept]).clamp(0.0, 2.0)
                fac = torch.clamp(1.0 - (2.0 * rho - 1.0) ** 3, min=0.2)
                mu_act[accept] = (mu_act[accept] * fac).clamp(min=1e-16)
                nu_act[accept] = 2.0
                improved = (act_red[accept] / cost_act[accept].clamp(min=1e-300)) > 1e-8
                stall_act[accept] = torch.where(improved, torch.zeros_like(stall_act[accept]), stall_act[accept] + 1)

            rej = ~accept
            if rej.any():
                mu_act[rej] = (mu_act[rej] * nu_act[rej]).clamp(max=1e11)
                nu_act[rej] = (nu_act[rej] * 2.0).clamp(max=64.0)
                stall_act[rej] += 1

        # Write back any remaining active trajectories
        if active_idx.numel() > 0:
            x_final[active_idx] = x_act
            rmax_eq_final[active_idx] = rmax_eq_act

        # --------------------- PHASE 2b: High-Precision Equilibrated Batched QR-LM Polish ---------------------
        # Uses un-squared QR([J_eq; sqrt(mu)*D]) + backtracking line search to smash kappa(J)!
        if polish_iters > 0:
            prom_mask = (rmax_eq_final > tol_eq_stop) & (rmax_eq_final < 5.0) & torch.isfinite(rmax_eq_final)
            if prom_mask.any():
                p_idx = torch.nonzero(prom_mask, as_tuple=False).squeeze(-1)
                if p_idx.numel() > 160:
                    best_order = torch.argsort(rmax_eq_final[p_idx])[:160]
                    p_idx = p_idx[best_order]
                xp = x_final[p_idx].clone()
                mup = torch.full((p_idx.numel(),), 1e-6, dtype=torch.float64, device=self.device)
                nup = torch.full((p_idx.numel(),), 2.5, dtype=torch.float64, device=self.device)
                stallp = torch.zeros((p_idx.numel(),), dtype=torch.int32, device=self.device)

                rp_raw, Jp_raw = self.ev.eval_residual_and_jacobian(xp)
                rp = rp_raw * self.row_w.unsqueeze(0)
                Jp = Jp_raw * self.row_w_col
                cp = 0.5 * (rp * rp).sum(dim=1)
                rmp = rp.abs().max(dim=1).values
                nj = torch.zeros(p_idx.numel(), dtype=torch.bool, device=self.device)

                for _ in range(polish_iters):
                    if p_idx.numel() == 0:
                        break
                    if nj.any():
                        if nj.float().mean().item() > 0.5:
                            rp_raw, Jp_raw = self.ev.eval_residual_and_jacobian(xp)
                            rp = rp_raw * self.row_w.unsqueeze(0)
                            Jp = Jp_raw * self.row_w_col
                            cp = 0.5 * (rp * rp).sum(dim=1)
                            rmp = rp.abs().max(dim=1).values
                        else:
                            ie = torch.nonzero(nj, as_tuple=False).squeeze(-1)
                            re_raw, Je_raw = self.ev.eval_residual_and_jacobian(xp[ie])
                            re = re_raw * self.row_w.unsqueeze(0)
                            Je = Je_raw * self.row_w_col
                            rp[ie] = re
                            Jp[ie] = Je
                            cp[ie] = 0.5 * (re * re).sum(dim=1)
                            rmp[ie] = re.abs().max(dim=1).values
                        nj.zero_()

                    done = (rmp <= tol_eq_stop) | (stallp >= 30) | (mup >= 1e7)
                    if done.any():
                        x_final[p_idx[done]] = xp[done]
                        rmax_eq_final[p_idx[done]] = rmp[done]
                        keep = ~done
                        if keep.sum().item() == 0:
                            p_idx = p_idx[keep]
                            break
                        p_idx = p_idx[keep]
                        xp = xp[keep]
                        mup = mup[keep]
                        nup = nup[keep]
                        stallp = stallp[keep]
                        rp = rp[keep]
                        Jp = Jp[keep]
                        cp = cp[keep]
                        rmp = rmp[keep]
                        nj = nj[keep]

                    dx, pred_red = self._qr_lm_step_solve(Jp, rp, mup, max_step=0.8)
                    x_try = xp + dx
                    vx = torch.isfinite(x_try).all(dim=1) & (x_try.abs().max(dim=1).values < 5e3)
                    xe = torch.where(vx.unsqueeze(1), x_try, xp)
                    rt = self.ev.eval_residual(xe) * self.row_w.unsqueeze(0)
                    ct = 0.5 * (rt * rt).sum(dim=1)
                    rmt = rt.abs().max(dim=1).values
                    act_red = cp - ct
                    acc = vx & torch.isfinite(ct) & (act_red > 0.0)

                    # Backtracking alpha = 0.4, 0.15 for curved banana-valley overshoots
                    for alpha in (0.4, 0.15):
                        rem = ~acc
                        if not rem.any():
                            break
                        ir = torch.nonzero(rem, as_tuple=False).squeeze(-1)
                        x_b = xp[ir] + alpha * dx[ir]
                        vb = torch.isfinite(x_b).all(dim=1) & (x_b.abs().max(dim=1).values < 5e3)
                        xb_e = torch.where(vb.unsqueeze(1), x_b, xp[ir])
                        rt_b = self.ev.eval_residual(xb_e) * self.row_w.unsqueeze(0)
                        ct_b = 0.5 * (rt_b * rt_b).sum(dim=1)
                        rm_b = rt_b.abs().max(dim=1).values
                        ok_b = vb & torch.isfinite(ct_b) & (ct_b < cp[ir])
                        if ok_b.any():
                            ir_ok = ir[ok_b]
                            x_try[ir_ok] = x_b[ok_b]
                            ct[ir_ok] = ct_b[ok_b]
                            rmt[ir_ok] = rm_b[ok_b]
                            act_red[ir_ok] = cp[ir_ok] - ct_b[ok_b]
                            acc[ir_ok] = True

                    if acc.any():
                        xp[acc] = x_try[acc]
                        cp[acc] = ct[acc]
                        rmp[acc] = rmt[acc]
                        nj[acc] = True
                        rho = (act_red[acc] / pred_red[acc]).clamp(0.0, 2.0)
                        fac = torch.clamp(1.0 - (2.0 * rho - 1.0) ** 3, min=0.2)
                        mup[acc] = (mup[acc] * fac).clamp(min=1e-24)
                        nup[acc] = 2.5
                        improved = (act_red[acc] / cp[acc].clamp(min=1e-300)) > 1e-8
                        stallp[acc] = torch.where(improved, torch.zeros_like(stallp[acc]), stallp[acc] + 1)
                    rej = ~acc
                    if rej.any():
                        mup[rej] = (mup[rej] * nup[rej]).clamp(max=1e8)
                        nup[rej] = (nup[rej] * 2.5).clamp(max=100.0)
                        stallp[rej] += 1

                if p_idx.numel() > 0:
                    x_final[p_idx] = xp
                    rmax_eq_final[p_idx] = rmp

        # Final exact residual & stability evaluation on full batch
        r_all = self.ev.eval_residual(x_final)
        res_max_np = r_all.abs().max(dim=1).values.cpu().numpy()
        res_l2_np = torch.linalg.norm(r_all, dim=1).cpu().numpy()
        alphas_np, _ = self.ev.eval_stability_only(x_final)
        alphas_np = alphas_np.cpu().numpy()
        x_out_np = x_final.cpu().numpy()
        torch.cuda.synchronize()
        elapsed = time.perf_counter() - t_start

        n_1e7 = int(np.sum(res_max_np < 1e-7))
        n_1e12 = int(np.sum(res_max_np < 1e-12))
        best_res = float(np.nanmin(res_max_np))
        if verbose:
            print(
                f"  [GPU-LM] PEP({self.s:2d},{self.p},{self.q}) B={B:4d} in {elapsed:5.1f}s | "
                f"best_res={best_res:.2e} | <1e-7: {n_1e7:4d} | <1e-12: {n_1e12:4d}"
            )

        return {
            "x": x_out_np,
            "res_max": res_max_np,
            "res_l2": res_l2_np,
            "alphas": alphas_np,
            "profiles": prof_names,
            "elapsed": elapsed,
            "n_converged_1e7": n_1e7,
            "n_converged_1e12": n_1e12,
        }


# ---------------------------------------------------------------------------
# Candidate Extraction, Deduplication, and Manifold Continuation
# ---------------------------------------------------------------------------

def candidate_fingerprint(A: np.ndarray, b: np.ndarray, i_stab_per_s: float) -> np.ndarray:
    c = np.sum(A, axis=1)
    return np.concatenate([np.sort(c), np.sort(b), [i_stab_per_s]])


def extract_candidate_record(
    x_vec: np.ndarray,
    s: int,
    p: int,
    q: int,
    res_max: float,
    res_l2: float,
    alphas: np.ndarray,
    strategy: str,
    is_near_miss: bool = False,
) -> Dict[str, Any]:
    A_list, b_list = unpack_tableau([float(v) for v in x_vec], s, zero=0.0)
    A_np = np.asarray(A_list, dtype=np.float64)
    b_np = np.asarray(b_list, dtype=np.float64)
    max_a = float(np.max(np.abs(A_np)))
    max_b = float(np.max(np.abs(b_np)))
    max_coeff = max(max_a, max_b)
    i_stab, i_per_s = compute_i_stab_from_alphas_np(alphas)
    c = np.sum(A_np, axis=1)
    return {
        "s": int(s),
        "p": int(p),
        "q": int(q),
        "strategy": strategy,
        "res_max": float(res_max),
        "res_l2": float(res_l2),
        "max_coeff": float(max_coeff),
        "I_stab_per_s": float(i_per_s),
        "I_stab": float(i_stab),
        "max_abs_A": max_a,
        "max_abs_b": max_b,
        "b_l1": float(np.sum(np.abs(b_np))),
        "c_min": float(np.min(c)),
        "c_max": float(np.max(c)),
        "is_near_miss": bool(is_near_miss),
        "A": A_list,
        "b": b_list,
    }


def quality_rank_key(rec: Dict[str, Any]) -> float:
    """Higher is better: strongly rewards I_stab/s and small max_coeff, plus low residual."""
    score = 4.5 * min(rec["I_stab_per_s"], 1.0)
    score -= 2.5 * math.log10(max(rec["max_coeff"], 1.0))
    if rec["res_max"] > 1e-11:
        score -= 0.5 * math.log10(max(rec["res_max"] / 1e-11, 1.0))
    return score


def deduplicate_candidates(
    records: List[Dict[str, Any]],
    dist_tol: float = 5e-3,
) -> List[Dict[str, Any]]:
    """
    Permutation-invariant deduplication keeping the highest-quality representative
    in each structural basin.
    """
    # Sort best quality first (converged before near-miss)
    ordered = sorted(
        records,
        key=lambda r: (0 if not r["is_near_miss"] else 1, -quality_rank_key(r), r["res_max"]),
    )
    kept: List[Dict[str, Any]] = []
    fps: List[np.ndarray] = []
    for rec in ordered:
        A = np.asarray(rec["A"], dtype=np.float64)
        b = np.asarray(rec["b"], dtype=np.float64)
        fp = candidate_fingerprint(A, b, rec["I_stab_per_s"])
        dup = False
        for old_fp in fps:
            d = float(np.sqrt(np.mean((fp - old_fp) ** 2)))
            if d < dist_tol:
                dup = True
                break
        if not dup:
            kept.append(rec)
            fps.append(fp)
    return kept


def generate_manifold_continuation_seeds(
    solver: BatchedGPULMSolver,
    base_xs: np.ndarray,
    n_total: int,
    rng_seed: int = 999,
) -> Tuple[np.ndarray, List[str]]:
    """
    Phase-3 Manifold Continuation: given converged solutions base_xs (K, n_vars),
    perturb along small-singular-value directions of J(x*) + gentle random directions
    to slide along the solution manifold toward higher I_stab/s and smaller max_coeff!
    """
    rng = np.random.default_rng(rng_seed)
    K, n_vars = base_xs.shape
    x_gpu = torch.tensor(base_xs, dtype=torch.float64, device=solver.device)
    _, J_gpu = solver.ev.eval_residual_and_jacobian(x_gpu)
    J_np = J_gpu.cpu().numpy()

    out = np.zeros((n_total, n_vars), dtype=np.float64)
    tags: List[str] = []

    # Precompute SVD right singular vectors for each base solution
    vts = []
    weights_list = []
    for k in range(K):
        _, S, Vt = np.linalg.svd(J_np[k], full_matrices=True)
        # Emphasize nullspace / smallest singular vectors!
        w = np.ones(n_vars, dtype=np.float64)
        s0 = max(float(S[0]) if len(S) else 1.0, 1e-8)
        w[: len(S)] = 1.0 / (1.0 + (S / (0.05 * s0)) ** 2)
        vts.append(Vt)
        weights_list.append(w)

    for i in range(n_total):
        k = i % K
        scale = float(10.0 ** rng.uniform(-2.0, -0.4))
        z = rng.normal(0.0, scale, size=n_vars)
        dx = vts[k].T @ (weights_list[k] * z)
        out[i] = base_xs[k] + dx
        tags.append("manifold_cont")
    return out, tags
